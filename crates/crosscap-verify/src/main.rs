//! Standalone independent semantic verifier binary (`crosscap-verify`).

use std::path::PathBuf;
use std::process::ExitCode;
use clap::Parser;
use crosscap_verify::verify_evidence_bundle;

#[derive(Parser, Debug)]
#[command(name = "crosscap-verify", about = "Independent semantic verifier for Crosscap evidence bundles")]
struct Args {
    /// Path to the evidence bundle directory.
    #[arg(long)]
    evidence: PathBuf,
    /// Optional expected git commit SHA to validate against source inputs.
    #[arg(long)]
    expected_commit: Option<String>,
}

fn main() -> ExitCode {
    let args = Args::parse();
    match verify_evidence_bundle(&args.evidence, args.expected_commit.as_deref()) {
        Ok(report) => {
            println!(
                "{}",
                serde_json::to_string_pretty(&report).unwrap_or_else(|_| "{}".into())
            );
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("VERIFICATION FAILED: {err}");
            ExitCode::FAILURE
        }
    }
}
