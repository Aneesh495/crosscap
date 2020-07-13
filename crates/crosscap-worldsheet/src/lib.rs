//! Unoriented worldsheet open/closed channel identities (Annulus, Mobius, Klein),
//! exact 2D Ising partition functions on non-orientable lattices, and cover-image correlators.

pub mod correlator;
pub mod ising;
pub mod modular;

pub use correlator::{
    compare_correlator_images_vs_fem, greens_function_images, CorrelatorComparison,
};
pub use ising::{
    compare_ising_enumeration_vs_transfer, ising_exact_enumeration, ising_transfer_matrix,
    IsingBoundary, IsingComparisonReport, IsingObservables,
};
pub use modular::{
    channel_identity_sweep, dedekind_eta_dd, hatted_eta_mobius_dd, hatted_eta_mobius_direct_f64,
    verify_mobius_p_identity_dd, ChannelIdentityPoint, ChannelSweepReport,
    WorldsheetChannelSummary,
};
