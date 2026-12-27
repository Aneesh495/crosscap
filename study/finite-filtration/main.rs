//! Standalone native CLI for abstract finite integer filtrations.
//! Reads only a small explicit list of synthetic simplex labels, no data service.
#[path = "../../crates/crosscap-topology/src/finite_filtration.rs"]
mod finite_filtration;

use finite_filtration::FiniteFiltration;
use std::io::{self, Read};

const MAX_BYTES: usize = 16_384;

fn parse(text: &str) -> Result<FiniteFiltration, String> {
    if text.len() > MAX_BYTES {
        return Err("input exceeds 16384 bytes".into());
    }
    let mut cells = Vec::new();
    for (i, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.split_whitespace();
        let time = fields
            .next()
            .and_then(|v| v.parse::<i32>().ok())
            .ok_or_else(|| format!("line {}: expected integer birth", i + 1))?;
        let vertices = fields
            .map(|v| v.parse::<u8>().map_err(|_| format!("line {}: invalid vertex", i + 1)))
            .collect::<Result<Vec<_>, _>>()?;
        if cells.len() >= 64 {
            return Err("cell count exceeds 64".into());
        }
        cells.push((vertices, time));
    }
    FiniteFiltration::new(&cells).map_err(|error| format!("invalid filtration: {:?}", error))
}

fn execute(args: &[String], input: &str) -> Result<String, String> {
    let usage = "usage: finite-filtration rank DIM SOURCE TARGET | barcode DIM | table DIM";
    let command = args.first().map(String::as_str).ok_or(usage)?;
    let dim = args.get(1).and_then(|v| v.parse::<usize>().ok()).filter(|v| *v <= 2).ok_or(usage)?;
    let f = parse(input)?;
    match command {
        "rank" if args.len() == 4 => {
            let s = args[2].parse::<i32>().map_err(|_| usage)?;
            let t = args[3].parse::<i32>().map_err(|_| usage)?;
            let rank = f.inclusion_rank(dim, s, t).map_err(|e| format!("invalid rank: {:?}", e))?;
            Ok(format!("{}\n", rank))
        }
        "barcode" if args.len() == 2 => {
            let mut out = String::from("birth\tdeath\tmultiplicity\n");
            for bar in f.barcode(dim).map_err(|e| format!("invalid barcode: {:?}", e))? {
                let death = bar.death.map(|x| x.to_string()).unwrap_or_else(|| "inf".into());
                out.push_str(&format!("{}\t{}\t{}\n", bar.birth, death, bar.multiplicity));
            }
            Ok(out)
        }
        "table" if args.len() == 2 => {
            let levels = f.levels();
            let mut out = String::from("source\ttarget\trank\n");
            for (i, &s) in levels.iter().enumerate() {
                for &t in &levels[i..] {
                    let rank = f.inclusion_rank(dim, s, t).map_err(|e| format!("invalid rank: {:?}", e))?;
                    out.push_str(&format!("{}\t{}\t{}\n", s, t, rank));
                }
            }
            Ok(out)
        }
        _ => Err(usage.into()),
    }
}

fn main() {
    let mut input = String::new();
    let outcome = io::stdin().take((MAX_BYTES + 1) as u64).read_to_string(&mut input)
        .map_err(|e| format!("invalid input: {}", e))
        .and_then(|_| execute(&std::env::args().skip(1).collect::<Vec<_>>(), &input));
    match outcome {
        Ok(output) => print!("{}", output),
        Err(error) => {
            eprintln!("{}", error);
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod cli_tests {
    use super::*;

    fn args(xs: &[&str]) -> Vec<String> {
        xs.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn explicit_boundary_birth_death_and_label_order() {
        let fixture = include_str!("fixtures/delayed-triangle.txt");
        assert_eq!(execute(&args(&["rank","0","0","3"]), fixture).unwrap(), "1\n");
        assert_eq!(execute(&args(&["rank","1","2","3"]), fixture).unwrap(), "1\n");
        assert_eq!(execute(&args(&["rank","1","2","4"]), fixture).unwrap(), "0\n");
        assert_eq!(execute(&args(&["barcode","1"]), fixture).unwrap(),
                   "birth\tdeath\tmultiplicity\n2\t4\t1\n");
        assert_eq!(execute(&args(&["table","1"]), fixture).unwrap().lines().count(),22);
        let reordered = fixture.lines().rev().collect::<Vec<_>>().join("\n");
        assert_eq!(execute(&args(&["barcode","0"]), fixture),execute(&args(&["barcode","0"]), &reordered));
        assert_eq!(execute(&args(&["barcode","2"]), include_str!("fixtures/sphere.txt")).unwrap(),
                   "birth\tdeath\tmultiplicity\n3\tinf\t1\n");
    }

    #[test]
    fn invalid_inputs_fail_without_result() {
        for bad in ["x 0", "0 256", "0 0 0", "0 0 1", "0 1\n0 1", "1 0\n0 1\n0 0 1"] {
            assert!(execute(&args(&["barcode","1"]), bad).is_err());
        }
        assert!(execute(&args(&["rank","1","2","1"]), "").is_err());
        assert!(execute(&args(&["barcode","3"]), "").is_err());
        assert!(execute(&args(&["rank","0","0","0","extra"]), "").is_err());
        assert!(execute(&args(&["barcode","0"]), &" ".repeat(MAX_BYTES+1)).is_err());
        let over = (0..65).map(|i| format!("0 {}",i)).collect::<Vec<_>>().join("\n");
        assert!(execute(&args(&["barcode","0"]), &over).is_err());
        assert_eq!(execute(&args(&["barcode","2"]), "").unwrap(), "birth\tdeath\tmultiplicity\n");
    }
}
