export const SURFACE_VERT = `#version 300 es
precision highp float;

layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_normal;
layout(location = 2) in float a_scalar;
layout(location = 3) in vec3 a_bary;

uniform mat4 u_mvp;
uniform mat4 u_model;

out vec3 v_normal;
out vec3 v_pos;
out float v_scalar;
out vec3 v_bary;

void main() {
  v_normal = normalize((u_model * vec4(a_normal, 0.0)).xyz);
  v_pos = (u_model * vec4(a_pos, 1.0)).xyz;
  v_scalar = a_scalar;
  v_bary = a_bary;
  gl_Position = u_mvp * vec4(a_pos, 1.0);
}
`;

export const SURFACE_FRAG = `#version 300 es
precision highp float;

in vec3 v_normal;
in vec3 v_pos;
in float v_scalar;
in vec3 v_bary;

uniform int u_color_mode; // 0 = eigenmode divergent, 1 = metric distortion
uniform float u_anim_phase;

out vec4 frag_color;

vec3 divergent_ramp(float val) {
  float t = clamp(val, -1.0, 1.0);
  vec3 neg_col = vec3(0.11, 0.45, 0.85);
  vec3 mid_col = vec3(0.93, 0.95, 0.98);
  vec3 pos_col = vec3(0.92, 0.34, 0.16);
  return t < 0.0 ? mix(mid_col, neg_col, -t) : mix(mid_col, pos_col, t);
}

vec3 distortion_ramp(float v) {
  float t = clamp(v, 0.0, 1.0);
  return mix(vec3(0.10, 0.65, 0.58), vec3(0.96, 0.62, 0.14), t);
}

void main() {
  vec3 n = normalize(v_normal);
  if (!gl_FrontFacing) {
    n = -n;
  }
  vec3 l1 = normalize(vec3(0.6, 0.8, 0.9));
  vec3 l2 = normalize(vec3(-0.7, -0.4, 0.5));
  float diff = 0.62 * max(dot(n, l1), 0.0) + 0.30 * max(dot(n, l2), 0.0);
  float amb = 0.28;

  vec3 base;
  if (u_color_mode == 0) {
    float val = v_scalar * cos(u_anim_phase);
    base = divergent_ramp(val);
    // Sharp nodal contour along scalar == 0
    float edge_dist = abs(v_scalar);
    float fw = max(fwidth(v_scalar), 0.005);
    float nodal = 1.0 - smoothstep(0.0, 1.8 * fw, edge_dist);
    base = mix(base, vec3(0.06, 0.09, 0.14), 0.72 * nodal);
  } else {
    base = distortion_ramp(v_scalar);
  }

  // Subtle mesh wireframe overlay from barycentric coordinates
  vec3 d = fwidth(v_bary);
  vec3 a3 = smoothstep(vec3(0.0), d * 1.15, v_bary);
  float edge_factor = min(min(a3.x, a3.y), a3.z);
  base = mix(vec3(0.14, 0.20, 0.30), base, mix(0.65, 1.0, edge_factor));

  vec3 lit = base * (amb + diff);
  frag_color = vec4(lit, 1.0);
}
`;

export const LINE_VERT = `#version 300 es
precision highp float;

layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_color;

uniform mat4 u_mvp;

out vec3 v_color;

void main() {
  v_color = a_color;
  gl_Position = u_mvp * vec4(a_pos, 1.0);
}
`;

export const LINE_FRAG = `#version 300 es
precision highp float;

in vec3 v_color;
out vec4 frag_color;

void main() {
  frag_color = vec4(v_color, 1.0);
}
`;
