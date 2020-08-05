//! Unoriented worldsheet open/closed channel identities (Annulus, Mobius, Klein),
//! exact 2D Ising partition functions on non-orientable lattices, and cover-image correlators.

pub mod correlator;
pub mod crosscap_states;
pub mod ising;
pub mod ising_pfaffian;
pub mod modular;

pub use correlator::{
    compare_correlator_images_vs_fem, greens_function_images, CorrelatorComparison,
};
pub use crosscap_states::{
    compute_fock_crosscap_coefficients, enumerate_fock_states_exact,
    verify_fock_crosscap_overlap, CrosscapOverlapReport,
};
pub use ising::{
    compare_ising_enumeration_vs_transfer, ising_exact_enumeration, ising_transfer_matrix,
    IsingBoundary, IsingComparisonReport, IsingObservables,
};
pub use ising_pfaffian::{
    onsager_bulk_log_z_per_site, run_ising_finite_size_scaling, IsingScalingPoint,
};
pub use modular::{
    channel_identity_sweep, dedekind_eta_dd, hatted_eta_mobius_dd, hatted_eta_mobius_direct_f64,
    verify_mobius_p_identity_dd, ChannelIdentityPoint, ChannelSweepReport,
    WorldsheetChannelSummary,
};
