//! Unoriented worldsheet open/closed channel identities (Annulus, Mobius, Klein),
//! exact 2D Ising partition functions on non-orientable lattices, and cover-image correlators.

pub mod bosonic_ghost_bc;
pub mod boundary_state_ishibashi;
pub mod cft_characters;
pub mod correlator;
pub mod coulomb_gas_mobius;
pub mod crosscap_states;
pub mod free_fermion_strip;
pub mod ising;
pub mod ising_correlators;
pub mod ising_pfaffian;
pub mod klein_minimal_models;
pub mod klein_orbifold_c2;
pub mod lattice_correlation_mc;
pub mod lu_wu_matrix;
pub mod modular;
pub mod open_closed_duality_suite;
pub mod open_descendants;
pub mod open_string_amplitude;
pub mod orbifold_partition;
pub mod parafermion_mobius;
pub mod potts_strip;
pub mod su2_wzw_crosscap;
pub mod superstring_nsr;
pub mod tachyon_instability;
pub mod tricritical_cft;
pub mod vertex_correlator;

pub use cft_characters::{
    evaluate_ising_characters_dd, verify_ising_cft_crosscap_duality, IsingCharacterTriple,
};
pub use correlator::{
    compare_correlator_images_vs_fem, greens_function_images, CorrelatorComparison,
};
pub use crosscap_states::{
    compute_fock_crosscap_coefficients, enumerate_fock_states_exact,
    verify_fock_crosscap_overlap, CrosscapOverlapReport,
};
pub use free_fermion_strip::{verify_majorana_c_half_casimir_scaling, MajoranaChainReport};
pub use ising::{
    compare_ising_enumeration_vs_transfer, ising_exact_enumeration, ising_transfer_matrix,
    IsingBoundary, IsingComparisonReport, IsingObservables,
};
pub use ising_correlators::{
    compare_mobius_cylinder_spin_correlator, compute_ising_spin_correlator,
    IsingSpinCorrelatorReport,
};
pub use ising_pfaffian::{
    onsager_bulk_log_z_per_site, run_ising_finite_size_scaling, IsingScalingPoint,
};
pub use lattice_correlation_mc::{run_ising_wolff_mc, IsingWolffReport};
pub use lu_wu_matrix::{evaluate_skew_pfaffian_abs, kaufman_torus_log_z_exact, LuWuProductReport};
pub use modular::{
    channel_identity_sweep, dedekind_eta_dd, hatted_eta_mobius_dd, hatted_eta_mobius_direct_f64,
    verify_mobius_p_identity_dd, ChannelIdentityPoint, ChannelSweepReport,
    WorldsheetChannelSummary,
};
pub use open_closed_duality_suite::{run_worldsheet_duality_suite, DualityLadderReport};
pub use open_descendants::{
    evaluate_bosonic_open_descendant_tadpole, OpenDescendantTadpoleReport,
};
pub use orbifold_partition::{evaluate_z2_orbifold_partition, OrbifoldPartitionReport};
pub use potts_strip::{compare_q3_potts_mobius_vs_enum, PottsMobiusReport};
pub use superstring_nsr::{verify_type_i_nsr_gso_cancellation, NsrSuperstringGsoReport};
pub use tricritical_cft::{verify_tricritical_ising_cft, TricriticalCftReport};
pub use vertex_correlator::{evaluate_rp2_vertex_correlator, CrosscapVertexCorrelatorReport};
