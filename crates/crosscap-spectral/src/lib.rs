//! Analytic mode sectors, heat kernel traces (mode summation vs cover projection),
//! Weyl small-t asymptotics, and regulated Gaussian Euclidean log-determinants.

pub mod analytic_modes;
pub mod bessel_lattice_sum;
pub mod cutoff_zeta_bridge;
pub mod determinant;
pub mod eigenvalue_bounds;
pub mod epstein_zeta;
pub mod heat_invariants;
pub mod heat_kernel;
pub mod heat_trace_moments;
pub mod kohn_sham_strip;
pub mod krein_bilinear;
pub mod kronecker_limit;
pub mod landau_levels_strip;
pub mod neumann_dirichlet_dtn;
pub mod ray_singer_torsion;
pub mod robin_modes;
pub mod scatter_phase_shift;
pub mod selberg_trace;
pub mod spectral_flow;
pub mod spectral_zeta_table;
pub mod sturm_liouville_1d;
pub mod trace_class_fredholm;
pub mod twopoint_propagator;
pub mod weyl_asymptotics;
pub mod weyl_remainder_spectral;
pub mod wkb_semiclassical;
pub mod zeta_special_functions;

pub use analytic_modes::{
    enumerate_analytic_modes, AnalyticMode, ModeFamily, SpectralQuery,
};
pub use bessel_lattice_sum::{bessel_k0, compare_bessel_images_vs_schwinger, BesselImageGreensReport};
pub use cutoff_zeta_bridge::{compare_heat_cutoff_vs_zeta, CutoffBridgePoint, CutoffBridgeReport};
pub use determinant::{
    compare_determinant_methods, compute_cutoff_determinant, compute_lattice_determinant,
    compute_zeta_determinant, DeterminantComparisonReport, DeterminantResult,
    ZeroModeConvention,
};
pub use eigenvalue_bounds::{
    check_universal_eigenvalue_bounds, temple_kato_enclosure, SpectralRatioBoundsReport,
};
pub use epstein_zeta::{
    compute_casimir_energy_dd, sweep_casimir_aspect_ratios, CasimirEnergyPoint,
};
pub use heat_invariants::{extract_heat_invariants, HeatInvariantsReport};
pub use heat_kernel::{
    compare_heat_trace_methods, heat_trace_cover_images_dd, heat_trace_cover_images_f64,
    heat_trace_mode_sum_dd, heat_trace_mode_sum_f64, HeatTraceComparison, HeatTracePoint,
};
pub use kronecker_limit::{compute_local_heat_profile, LocalHeatProfilePoint, LocalHeatProfileReport};
pub use neumann_dirichlet_dtn::{analyze_krein_spectral_shift, KreinShiftPoint, KreinShiftReport};
pub use robin_modes::{enumerate_robin_spectrum, solve_robin_transverse_roots, RobinMode, RobinSpectrumReport};
pub use selberg_trace::{verify_periodic_orbit_trace_formula, TraceFormulaComparison};
pub use spectral_flow::{evaluate_mobius_spectral_flow, SpectralFlowReport, SpectralFlowSample};
pub use spectral_zeta_table::{
    build_precision_ladder, compute_spectral_zeta_summary, hatted_eta_mobius_qd212,
    PrecisionLadderEntry, SpectralZetaSummary,
};
pub use twopoint_propagator::{
    evaluate_spectral_propagator_equivariance, TwoPointPropagatorReport,
};
pub use weyl_asymptotics::{analyze_weyl_staircase, WeylAsymptoticsReport, WeylStaircasePoint};
