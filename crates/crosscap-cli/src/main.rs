//! Main CLI entrypoint for the `crosscap` laboratory executable.

mod acceptance;
mod campaigns;
mod studies_driver;
mod sublevel;
mod svg_export;
mod walkthrough;

use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;
use clap::{Parser, Subcommand};
use crosscap_server::{serve_lab, ServerConfig};
use crosscap_types::{sha256_hex, GateStatus};

#[derive(Parser, Debug)]
#[command(name = "crosscap", about = "Mobius geometry, discrete topology, spectral determinants, and unoriented worldsheet lab")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand, Debug)]
enum Cmd {
    Doctor,
    Fixtures {
        #[arg(long)]
        out: PathBuf,
    },
    Mesh {
        #[arg(long)]
        out: PathBuf,
    },
    Topology {
        #[arg(long)]
        out: PathBuf,
    },
    /// Compute exact F2 sublevel dimensions for a caller-supplied vertex field.
    Sublevel {
        #[arg(long)]
        surface: String,
        #[arg(long)]
        n_sigma: usize,
        #[arg(long)]
        n_tau: usize,
        #[arg(long)]
        field: PathBuf,
        #[arg(long)]
        alternating_diagonals: bool,
        #[arg(long)]
        flip_odd_column_gauge: bool,
    },
    Spectrum {
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value = "spectrum-cli")]
        run_id: String,
    },
    Worldsheet {
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value = "worldsheet-cli")]
        run_id: String,
    },
    Walkthrough {
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value = "demo")]
        run_id: String,
    },
    Bench {
        #[arg(long)]
        out: PathBuf,
    },
    Stress {
        #[arg(long)]
        out: PathBuf,
    },
    Validate {
        /// Output directory, which must be empty or not exist.
        #[arg(long)]
        out: PathBuf,
    },
    Acceptance {
        #[arg(long)]
        run_id: String,
        #[arg(long, default_value = "diagnostic")]
        profile: String,
        #[arg(long)]
        out: PathBuf,
    },
    Serve {
        #[arg(long, default_value_t = 8420)]
        port: u16,
        #[arg(long, default_value = "web")]
        web_root: PathBuf,
    },
    Studies {
        #[arg(long)]
        out: PathBuf,
    },
    Steklov {
        #[arg(long, default_value_t = 1.0)]
        width: f64,
        #[arg(long, default_value_t = 4.0)]
        length: f64,
    },
    SpectralFlow {
        #[arg(long, default_value_t = 1.0)]
        width: f64,
        #[arg(long, default_value_t = 3.0)]
        length: f64,
    },
    Package {
        #[arg(long)]
        run_id: String,
        #[arg(long)]
        out: PathBuf,
    },
}

fn find_verifier_binary() -> PathBuf {
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            let cand = dir.join("crosscap-verify");
            if cand.is_file() {
                return cand;
            }
        }
    }
    let rel = PathBuf::from("target/release/crosscap-verify");
    if rel.is_file() {
        return rel;
    }
    PathBuf::from("target/debug/crosscap-verify")
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let res = match cli.cmd {
        Cmd::Doctor => campaigns::run_doctor(),
        Cmd::Fixtures { out } => campaigns::run_fixtures(&out),
        Cmd::Mesh { out } => campaigns::run_mesh_stage(&out),
        Cmd::Topology { out } => campaigns::run_topology_stage(&out),
        Cmd::Sublevel { surface, n_sigma, n_tau, field, alternating_diagonals, flip_odd_column_gauge } =>
            sublevel::run(&surface, n_sigma, n_tau, &field, alternating_diagonals, flip_odd_column_gauge),
        Cmd::Spectrum { out, run_id } => campaigns::run_spectrum_stage(&out, &run_id),
        Cmd::Worldsheet { out, run_id } => campaigns::run_worldsheet_stage(&out, &run_id),
        Cmd::Walkthrough { out, run_id } => {
            walkthrough::execute_integrated_walkthrough(&out, &run_id).map(|r| {
                println!("{}", serde_json::to_string_pretty(&r).unwrap_or_default());
            })
        }
        Cmd::Bench { out } => campaigns::run_bench_stage(&out),
        Cmd::Stress { out } => campaigns::run_stress_stage(&out),
        Cmd::Validate { out } => {
            let verifier = find_verifier_binary();
            acceptance::run_acceptance_campaign("validate-diag", "diagnostic", &out, &verifier)
                .and_then(|acc| {
                    println!("{}", serde_json::to_string_pretty(&acc)?);
                    if acc.overall_status == GateStatus::Failed {
                        Err(crosscap_types::CrosscapError::VerificationRejected {
                            gate: "validate".into(),
                            reason: "one or more gates failed".into(),
                        })
                    } else {
                        Ok(())
                    }
                })
        }
        Cmd::Acceptance { run_id, profile, out } => {
            let verifier = find_verifier_binary();
            acceptance::run_acceptance_campaign(&run_id, &profile, &out, &verifier).and_then(|acc| {
                println!("{}", serde_json::to_string_pretty(&acc)?);
                if acc.overall_status != GateStatus::Passed {
                    Err(crosscap_types::CrosscapError::VerificationRejected {
                        gate: "acceptance".into(),
                        reason: format!("acceptance ended with status {:?}", acc.overall_status),
                    })
                } else {
                    Ok(())
                }
            })
        }
        Cmd::Serve { port, web_root } => serve_lab(ServerConfig::new(port, web_root), None),
        Cmd::Studies { out } => studies_driver::generate_extended_study_datasets(&out),
        Cmd::Steklov { width, length } => crosscap_fem::solve_steklov_fem_schur(
            crosscap_types::SurfaceKind::Mobius,
            width,
            length,
            8,
            20,
            crosscap_types::TwistSector::Untwisted,
            6,
        )
        .map(|rep| println!("{}", serde_json::to_string_pretty(&rep).unwrap_or_default())),
        Cmd::SpectralFlow { width, length } => crosscap_spectral::evaluate_mobius_spectral_flow(
            width,
            length,
            crosscap_types::BoundaryCondition::Dirichlet,
            16,
        )
        .map(|rep| println!("{}", serde_json::to_string_pretty(&rep).unwrap_or_default())),
        Cmd::Package { run_id, out } => package_release(&run_id, &out),
    };

    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("ERROR: {err}");
            ExitCode::FAILURE
        }
    }
}

fn package_release(run_id: &str, out_dir: &PathBuf) -> crosscap_types::Result<()> {
    let names = ["crosscap", "crosscap-verify"];
    let release_dir = PathBuf::from("target/release");
    for name in names {
        let src = release_dir.join(name);
        if !src.is_file() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::NotFound,
                format!("required release binary missing: {}", src.display()),
            )
            .into());
        }
    }

    fs::create_dir_all(out_dir)?;
    let mut bins = Vec::new();
    for name in names {
        let dst = out_dir.join(name);
        fs::copy(release_dir.join(name), &dst)?;
        let digest = sha256_hex(&fs::read(&dst)?);
        bins.push((name.to_string(), digest));
    }
    let meta = serde_json::json!({
        "run_id": run_id,
        "binaries": bins,
        "license": "MIT",
    });
    fs::write(out_dir.join("RELEASE_MANIFEST.json"), serde_json::to_vec_pretty(&meta)?)?;
    Ok(())
}
