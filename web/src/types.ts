export interface LabRequest {
  surface: string;
  width: number;
  length: number;
  major_radius?: number;
  half_twists?: number;
  seam_tau?: number;
  n_sigma?: number;
  n_tau?: number;
  boundary_condition?: string;
  twist_sector?: string;
  mode_index?: number;
  mass?: number;
  use_pullback_metric?: boolean;
  num_transport_loops?: number;
}

export interface FrameSample {
  step: number;
  path_param: number;
  sigma: number;
  tau: number;
  position_3d: [number, number, number];
  e1_3d: [number, number, number];
  e2_3d: [number, number, number];
  normal_3d: [number, number, number];
  orientation_parity: number;
}

export interface GeometryResponse {
  domain: {
    kind: string;
    width: number;
    length: number;
    seam_orientation: string;
    seam_tau: number;
  };
  embedding_name: string;
  diagnostics: {
    min_metric_det: number;
    max_metric_det: number;
    max_flatness_deviation: number;
    min_gauss_curvature: number;
    max_gauss_curvature: number;
    max_abs_mean_curvature: number;
    embedded_area: number;
    intrinsic_flat_area: number;
    self_intersection_detected: boolean;
  };
  transport: {
    num_loops: number;
    normal_dot_product: number;
    transverse_frame_dot: number;
    orientation_preserved: boolean;
    max_orthonormality_defect: number;
    samples: FrameSample[];
  };
  grid_n_sigma: number;
  grid_n_tau: number;
  positions_3d: [number, number, number][];
  normals_3d: [number, number, number][];
  flat_coords_2d: [number, number][];
  metric_distortion: number[];
  gauss_curvature: number[];
  seam_curve_3d: [number, number, number][];
  boundary_loops: { loop_index: number; total_length: number; segments: string[] }[];
}

export interface SpectrumResponse {
  solver_path: string;
  num_dofs: number;
  numerical_eigenvalues: number[];
  analytic_eigenvalues: number[];
  analytic_modes: {
    n: number;
    r_abs: number;
    real_multiplicity: number;
    eigenvalue: number;
    reflection_parity: number;
  }[];
  max_eigen_residual: number;
  orthogonality_defect: number;
  seam_constraint_residual: number;
  selected_mode_index: number;
  raw_mode_field: number[];
  raw_n_sigma: number;
  raw_n_tau: number;
  refinement: {
    levels: { mesh_h: number; num_dofs: number; lowest_eigenvalues: number[] }[];
    errors_first_nonzero: number[];
    mean_convergence_order: number;
  };
}

export interface TopologyResponse {
  summary: {
    vertices: number;
    edges: number;
    faces: number;
    euler_characteristic: number;
    connected_components: number;
    boundary_edges: number;
    seam_edges: number;
  };
  homology: {
    orientability: { Orientable?: unknown; NonOrientable?: { conflict_edge: number; obstruction_cycle_edges: number[] } };
    boundary_component_count: number;
    betti_z2: [number, number, number];
    betti_z: [number, number, number];
    torsion_h1_z: string[];
    relative_betti_z2: [number, number, number];
    relative_betti_z: [number, number, number];
    relative_torsion_h1_z: string[];
  };
  chain_identity_d1_d2_zero_z: boolean;
  chain_identity_d1_d2_zero_z2: boolean;
  vertices: { id: number; sigma: number; tau: number; is_boundary: boolean; is_seam: boolean }[];
  edges: { id: number; v0: number; v1: number; is_boundary: boolean; is_seam: boolean; transition_sign: number }[];
  faces: { id: number; vertices: [number, number, number]; intrinsic_area: number }[];
}

export interface HeatTraceResponse {
  max_abs_diff: number;
  max_rel_diff: number;
  points: {
    t: number;
    mode_sum_f64: number;
    cover_images_f64: number;
    weyl_two_term_asymptotic: number;
    rel_diff: number;
  }[];
}

export interface DeterminantResponse {
  mass: number;
  zeta_f64: { regulated_log_det_prime: number; zero_mode: { num_zero_modes: number; omitted_volume_factor: number } };
  zeta_dd106: { regulated_log_det_prime: number };
  zeta_split_invariance_diff: number;
  cutoff_mode_sum: { bare_log_det: number; uv_counterterm_subtraction: number; regulated_log_det_prime: number };
  lattice_fem: { regulated_log_det_prime: number };
  mobius_over_annulus_log_ratio_zeta: number;
  mobius_over_annulus_log_ratio_lattice: number;
  ratio_agreement_diff: number;
}

export interface WorldsheetResponse {
  sweep: {
    max_mobius_osc_rel_err: number;
    max_annulus_rel_err: number;
    max_klein_rel_err: number;
    points: {
      t_open: number;
      l_closed: number;
      open_oscillator_trace: number;
      closed_oscillator_transformed: number;
      oscillator_rel_error_f64: number;
      oscillator_rel_error_dd106: number;
    }[];
  };
  summary: {
    oscillator_parity_convention: string;
    modulus_relation: string;
    omitted_string_ingredients: string[];
    tadpole_assumption_note: string;
  };
}

export interface IsingResponse {
  n_sigma: number;
  n_tau: number;
  beta: number;
  mobius_transfer: { log_z: number; free_energy_per_site: number };
  cylinder_transfer: { log_z: number; free_energy_per_site: number };
  mobius_enum_rel_diff: number;
  finite_size_log_z_shift: number;
}

export interface CasimirResponse {
  casimir_sweep: {
    points: {
      aspect_ratio: number;
      length: number;
      mobius_casimir: number;
      annulus_casimir: number;
    }[];
  };
  weyl_staircase: {
    lambda_max: number;
    area_coefficient: number;
    perimeter_coefficient: number;
    max_staircase_residual: number;
  };
  selberg_trace: {
    t: number;
    spectral_trace: number;
    orbit_trace: number;
    rel_diff: number;
  } | null;
}

export interface GeodesicsResponse {
  trajectory: {
    total_arc_length: number;
    seam_crossings: number;
    final_position: [number, number];
    points_3d: [number, number, number][];
    flat_points: [number, number][];
  };
  conformal: {
    max_beltrami_mu: number;
    boundary_centerline_linking: number;
  };
  gauss_bonnet: {
    integral_k_da: number;
    integral_kg_ds: number;
    euler_defect: number;
    willmore_energy: number;
  };
}

export interface HodgeResponse {
  stiefel_whitney: {
    is_cocycle: boolean;
    is_coboundary_trivial: boolean;
    longitudinal_pairing_mod2: number;
    cohomology_betti_z2: [number, number, number];
  };
  twisted_homology: {
    twisted_betti: [number, number, number];
    euler_characteristic: number;
  };
  hodge_untwisted: { num_harmonic_modes: number; lowest_nonzero_eigenvalue: number };
  hodge_twisted: { num_harmonic_modes: number; lowest_nonzero_eigenvalue: number };
}

export interface PdeResponse {
  heat_pde: {
    steps: number;
    initial_l2_norm: number;
    final_l2_norm: number;
    estimated_decay_rate: number;
  };
  wave_pde: {
    steps: number;
    initial_energy: number;
    max_relative_energy_drift: number;
  };
  fock_crosscap: {
    modular_t: number;
    fock_overlap: number;
    hatted_eta_reference: number;
    rel_diff: number;
  };
  tadpole_so32: {
    chan_paton_n: number;
    dilaton_tadpole_amplitude: number;
    is_tadpole_cancelled: boolean;
  };
  orbifold: {
    radius: number;
    s_duality_rel_diff_dd106: number;
  };
}
