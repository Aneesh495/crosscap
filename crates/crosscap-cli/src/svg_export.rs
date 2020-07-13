//! Native deterministic SVG figure exporters stamped with run identity and raw data.

use std::fmt::Write;
use crosscap_worldsheet::ChannelSweepReport;
use crosscap_fem::RefinementStudyResult;

/// Render an open-vs-closed crosscap channel identity error curve as clean standalone SVG.
pub fn render_channel_identity_svg(sweep: &ChannelSweepReport, run_id: &str) -> String {
    let w = 760.0;
    let h = 420.0;
    let pad_l = 80.0;
    let pad_r = 30.0;
    let pad_t = 50.0;
    let pad_b = 65.0;
    let plot_w = w - pad_l - pad_r;
    let plot_h = h - pad_t - pad_b;

    let mut svg = String::new();
    let _ = writeln!(svg, r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">"##);
    let _ = writeln!(svg, r##"<rect width="{w}" height="{h}" fill="#ffffff"/>"##);
    let _ = writeln!(
        svg,
        r##"<text x="{pad_l}" y="28" font-family="Helvetica, sans-serif" font-size="16" font-weight="bold" fill="#172a40">Mobius Open/Closed Channel Identity Verification (run: {run_id})</text>"##
    );

    let x0 = pad_l;
    let y0 = pad_t + plot_h;
    let x1 = pad_l + plot_w;
    let _ = writeln!(svg, r##"<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y0}" stroke="#334155" stroke-width="1.5"/>"##);
    let _ = writeln!(svg, r##"<line x1="{x0}" y1="{pad_t}" x2="{x0}" y2="{y0}" stroke="#334155" stroke-width="1.5"/>"##);

    let ts: Vec<f64> = sweep.points.iter().map(|p| p.t_open.log10()).collect();
    let t_min = ts.iter().copied().fold(f64::INFINITY, f64::min);
    let t_max = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max).max(t_min + 1e-6);

    let log_errs_f64: Vec<f64> = sweep
        .points
        .iter()
        .map(|p| p.oscillator_rel_error_f64.max(1e-34).log10())
        .collect();
    let log_errs_dd: Vec<f64> = sweep
        .points
        .iter()
        .map(|p| p.oscillator_rel_error_dd106.max(1e-34).log10())
        .collect();

    let y_min = -35.0;
    let y_max = -10.0;

    let map_x = |lx: f64| pad_l + ((lx - t_min) / (t_max - t_min)) * plot_w;
    let map_y = |ly: f64| pad_t + ((y_max - ly.clamp(y_min, y_max)) / (y_max - y_min)) * plot_h;

    for tick in [-34, -30, -25, -20, -15, -10] {
        let yy = map_y(tick as f64);
        let _ = writeln!(svg, r##"<line x1="{x0}" y1="{yy:.1}" x2="{x1}" y2="{yy:.1}" stroke="#e2e8f0" stroke-dasharray="4,4"/>"##);
        let tx = x0 - 8.0;
        let ty = yy + 4.0;
        let _ = writeln!(svg, r##"<text x="{tx}" y="{ty:.1}" text-anchor="end" font-family="monospace" font-size="11" fill="#475569">1e{tick}</text>"##);
    }

    let mut path_f64 = String::new();
    let mut path_dd = String::new();
    for (i, &lt) in ts.iter().enumerate() {
        let px = map_x(lt);
        let py1 = map_y(log_errs_f64[i]);
        let py2 = map_y(log_errs_dd[i]);
        let cmd = if i == 0 { "M" } else { "L" };
        let _ = write!(path_f64, "{cmd}{px:.2},{py1:.2} ");
        let _ = write!(path_dd, "{cmd}{px:.2},{py2:.2} ");
    }
    let _ = writeln!(svg, r##"<path d="{path_f64}" fill="none" stroke="#c2410c" stroke-width="2.2"/>"##);
    let _ = writeln!(svg, r##"<path d="{path_dd}" fill="none" stroke="#0369a1" stroke-width="2.2"/>"##);

    for (i, &lt) in ts.iter().enumerate() {
        let px = map_x(lt);
        let py1 = map_y(log_errs_f64[i]);
        let py2 = map_y(log_errs_dd[i]);
        let _ = writeln!(svg, r##"<circle cx="{px:.2}" cy="{py1:.2}" r="3.5" fill="#c2410c"/>"##);
        let _ = writeln!(svg, r##"<circle cx="{px:.2}" cy="{py2:.2}" r="3.5" fill="#0369a1"/>"##);
    }

    let xm = pad_l + 0.5 * plot_w;
    let ym = h - 18.0;
    let _ = writeln!(svg, r##"<text x="{xm}" y="{ym}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="12" fill="#1e293b">log10(t_open)</text>"##);
    let _ = writeln!(svg, r##"<text x="500" y="75" font-family="Helvetica, sans-serif" font-size="12" fill="#c2410c">IEEE-754 f64 relative error</text>"##);
    let _ = writeln!(svg, r##"<text x="500" y="95" font-family="Helvetica, sans-serif" font-size="12" fill="#0369a1">DdReal 106-bit relative error</text>"##);
    let _ = writeln!(svg, "</svg>");
    svg
}

/// Render FEM mesh refinement convergence log-log plot as standalone SVG.
pub fn render_refinement_svg(study: &RefinementStudyResult, run_id: &str) -> String {
    let w = 720.0;
    let h = 400.0;
    let pad_l = 80.0;
    let pad_r = 30.0;
    let pad_t = 50.0;
    let pad_b = 60.0;
    let plot_w = w - pad_l - pad_r;
    let plot_h = h - pad_t - pad_b;

    let hs: Vec<f64> = study.levels.iter().map(|l| l.mesh_h.log10()).collect();
    let es: Vec<f64> = study.errors_first_nonzero.iter().map(|e| e.max(1e-16).log10()).collect();
    let h_min = hs.iter().copied().fold(f64::INFINITY, f64::min);
    let h_max = hs.iter().copied().fold(f64::NEG_INFINITY, f64::max).max(h_min + 1e-4);
    let e_min = es.iter().copied().fold(f64::INFINITY, f64::min) - 0.5;
    let e_max = es.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 0.5;

    let map_x = |lx: f64| pad_l + ((lx - h_min) / (h_max - h_min)) * plot_w;
    let map_y = |ly: f64| pad_t + ((e_max - ly) / (e_max - e_min)) * plot_h;

    let mut svg = String::new();
    let _ = writeln!(svg, r##"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">"##);
    let _ = writeln!(svg, r##"<rect width="{w}" height="{h}" fill="#ffffff"/>"##);
    let ord = study.mean_convergence_order;
    let _ = writeln!(
        svg,
        r##"<text x="{pad_l}" y="28" font-family="Helvetica, sans-serif" font-size="16" font-weight="bold" fill="#172a40">P1 Quotient FEM Convergence (mean order {ord:.3}, run: {run_id})</text>"##
    );
    let y0 = pad_t + plot_h;
    let x1 = pad_l + plot_w;
    let _ = writeln!(svg, r##"<line x1="{pad_l}" y1="{y0}" x2="{x1}" y2="{y0}" stroke="#334155" stroke-width="1.5"/>"##);
    let _ = writeln!(svg, r##"<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{y0}" stroke="#334155" stroke-width="1.5"/>"##);

    let mut path = String::new();
    for (i, (&lh, &le)) in hs.iter().zip(es.iter()).enumerate() {
        let px = map_x(lh);
        let py = map_y(le);
        let cmd = if i == 0 { "M" } else { "L" };
        let _ = write!(path, "{cmd}{px:.2},{py:.2} ");
    }
    let _ = writeln!(svg, r##"<path d="{path}" fill="none" stroke="#0f766e" stroke-width="2.5"/>"##);
    for (&lh, &le) in hs.iter().zip(es.iter()) {
        let px = map_x(lh);
        let py = map_y(le);
        let _ = writeln!(svg, r##"<circle cx="{px:.2}" cy="{py:.2}" r="4" fill="#0f766e"/>"##);
    }
    let xm = pad_l + 0.5 * plot_w;
    let ym = h - 18.0;
    let _ = writeln!(svg, r##"<text x="{xm}" y="{ym}" text-anchor="middle" font-family="Helvetica, sans-serif" font-size="12" fill="#1e293b">log10(mesh_h)</text>"##);
    let _ = writeln!(svg, "</svg>");
    svg
}
