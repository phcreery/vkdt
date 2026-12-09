#include "modules/api.h"

#include <math.h>
#include <string.h>

// per-image panorama warp. the heavy lifting is in main.comp; this file only
// sizes the output buffer and packs the derived constants into one uniform.

typedef struct shader_params_t
{
  // columns of the pitch/roll rotation, dot()ed with the sphere vector in the
  // shader. hugin's TransformVector is M^T v, hence the transpose.
  float R[3][4];
  float abc[4];    // radial a,b,c
  float shift[4];  // lens centre shift d,e in full-resolution pixels
  float misc[4];   // hfov src [deg], hfov dst [deg], feather [px], yaw [deg]
  int   proj[4];   // source projection, destination projection
  float dims[4];   // full source width, full source height
  float tca_r[4];  // red tca polynomial a,b,c,d
  float tca_b[4];  // blue tca polynomial a,b,c,d
} shader_params_t;

static inline float
param_f(dt_module_t *m, const char *name)
{
  const int i = dt_module_get_param(m->so, dt_token(name));
  return i < 0 ? 0.0f : dt_module_param_float(m, i)[0];
}

static inline int
param_i(dt_module_t *m, const char *name)
{
  const int i = dt_module_get_param(m->so, dt_token(name));
  return i < 0 ? 0 : dt_module_param_int(m, i)[0];
}

void
modify_roi_out(
    dt_graph_t  *graph,
    dt_module_t *module)
{
  dt_roi_t *out = &module->connector[1].roi;
  *out = module->connector[0].roi;
  const int wd = param_i(module, "width");
  const int ht = param_i(module, "height");
  if(wd > 0) out->full_wd = wd;
  if(ht > 0) out->full_ht = ht;
  if(out->wd == 0 || out->wd > out->full_wd) out->wd = out->full_wd;
  if(out->ht == 0 || out->ht > out->full_ht) out->ht = out->full_ht;
}

void
modify_roi_in(
    dt_graph_t  *graph,
    dt_module_t *module)
{
  dt_roi_t *in  = &module->connector[0].roi;
  dt_roi_t *out = &module->connector[1].roi;
  if(out->full_wd == 0 || out->full_ht == 0 || out->wd == 0) return;
  // let the source follow the output preview scale. full resolution export
  // thus requests full resolution sources.
  const float s = MIN(1.0f, (float)out->wd / (float)out->full_wd);
  in->wd = MAX(1, (int)(in->full_wd * s + 0.5f));
  in->ht = MAX(1, (int)(in->full_ht * s + 0.5f));
  in->marker = (in->marker & ~s_roi_mark_hard) | s_roi_mark_soft;
}

dt_graph_run_t
check_params(
    dt_module_t *module,
    uint32_t     parid,
    uint32_t     num,
    void        *oldval)
{
  const dt_token_t name = module->so->param[parid]->name;
  if(name == dt_token("width") || name == dt_token("height"))
    return s_graph_run_all; // buffer dimensions changed
  return s_graph_run_record_cmd_buf;
}

void
commit_params(
    dt_graph_t  *graph,
    dt_module_t *module)
{
  (void)graph;
  shader_params_t *p = (shader_params_t *)module->committed_param;
  memset(p, 0, sizeof(*p));

  // M = Rx(-pitch) * Rz(-roll), same as hugin's SetMatrix(-pitch, 0, -roll, 0)
  // with cl == 0. store its columns.
  const float pitch = param_f(module, "pitch") * (float)M_PI / 180.0f;
  const float roll  = param_f(module, "roll")  * (float)M_PI / 180.0f;
  const float ca = cosf(-pitch), sa = sinf(-pitch);
  const float cc = cosf(-roll),  sc = sinf(-roll);
  p->R[0][0] =  cc;      p->R[0][1] = -ca*sc;  p->R[0][2] =  sa*sc;
  p->R[1][0] =  sc;      p->R[1][1] =  ca*cc;  p->R[1][2] = -sa*cc;
  p->R[2][0] =  0.0f;    p->R[2][1] =  sa;     p->R[2][2] =  ca;

  const int iabc = dt_module_get_param(module->so, dt_token("abc"));
  if(iabc >= 0)
  {
    const float *v = dt_module_param_float(module, iabc);
    p->abc[0] = v[0];
    p->abc[1] = v[1];
    p->abc[2] = v[2];
  }
  const int ishift = dt_module_get_param(module->so, dt_token("shift"));
  if(ishift >= 0)
  {
    const float *v = dt_module_param_float(module, ishift);
    p->shift[0] = v[0];
    p->shift[1] = v[1];
  }

  p->misc[0] = param_f(module, "hfov");
  p->misc[1] = param_f(module, "desthfov");
  p->misc[2] = param_f(module, "feather");
  p->misc[3] = param_f(module, "yaw");
  p->proj[0] = param_i(module, "srcproj");
  p->proj[1] = param_i(module, "destproj");
  p->dims[0] = (float)module->connector[0].roi.full_wd;
  p->dims[1] = (float)module->connector[0].roi.full_ht;
  const int itr = dt_module_get_param(module->so, dt_token("tca red"));
  if(itr >= 0)
  {
    const float *v = dt_module_param_float(module, itr);
    for(int i=0;i<4;i++) p->tca_r[i] = v[i];
  }
  const int itb = dt_module_get_param(module->so, dt_token("tca blue"));
  if(itb >= 0)
  {
    const float *v = dt_module_param_float(module, itb);
    for(int i=0;i<4;i++) p->tca_b[i] = v[i];
  }
}

void
create_nodes(
    dt_graph_t  *graph,
    dt_module_t *module)
{
  dt_roi_t roi = module->connector[1].roi;
  const int id = dt_node_add(graph, module, "pano", "main",
      roi.wd, roi.ht, 1, 0, 0, 2,
      "input",  "read",  "*",    "*",   dt_no_roi,
      "output", "write", "rgba", "f16", &roi);
  dt_connector_copy(graph, module, 0, id, 0);
  dt_connector_copy(graph, module, 1, id, 1);
}

int
init(dt_module_t *mod)
{
  mod->committed_param_size = sizeof(shader_params_t);
  return 0;
}
