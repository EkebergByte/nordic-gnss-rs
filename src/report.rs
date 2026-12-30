//! Standalone light geodetic survey-sheet HTML report generator.

use std::fmt::Write as FmtWrite;
use std::fs;
use std::io;
use std::path::Path;

use crate::coords::{compute_az_el, ecef_to_geodetic, ReferencePoint};
use crate::metrics::{EpochRecord, ValidationReport};
use crate::types::{EpochSolution, Geodetic, Vec3};

/// Precomputed display payload for one mode tab inside the HTML report.
pub struct ModeView {
    pub id: &'static str,
    pub kpi_html: String,
    pub enu_svg: String,
}

/// Writes a self-contained light HTML report with interactive V1/V2/V3 tab switching.
#[allow(clippy::too_many_arguments)]
pub fn write_comparison_html_report(
    path: &Path,
    station_label: &str,
    initial_mode: &str,
    station_geo: Geodetic,
    station_ecef: Vec3,
    first_solution: &EpochSolution,
    epochs_total: usize,
    views: &[ModeView],
) -> io::Result<()> {
    if views.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cannot generate HTML report with 0 mode views",
        ));
    }

    let mut sat_rays = String::new();
    let mut sat_svg_nodes = String::new();
    let mut sat_table_rows = String::new();

    for (idx, sat) in first_solution.satellites.iter().enumerate() {
        let Ok(sat_geo) = ecef_to_geodetic(sat.pos_ecef) else {
            continue;
        };
        let look = compute_az_el(station_ecef, sat.pos_ecef).ok();
        let (el_deg, az_deg) = look
            .map(|l| (l.el_deg(), l.az_deg()))
            .unwrap_or((0.0, 0.0));
        let alt_km = sat_geo.height_m / 1000.0;
        let residual_m = first_solution
            .residuals_m
            .get(idx)
            .copied()
            .unwrap_or(f64::NAN);
        let clock_us = sat.clock_bias_s * 1e6;

        let r = ((90.0 - el_deg.clamp(0.0, 90.0)) / 90.0) * 142.0;
        let az_rad = az_deg.to_radians();
        let sx = 190.0 + r * az_rad.sin();
        let sy = 190.0 - r * az_rad.cos();
        let angle_deg = az_deg + 90.0;

        let res_str = if residual_m.is_finite() {
            format!("{residual_m:+.2} m")
        } else {
            "—".to_string()
        };
        let ray_color = if !residual_m.is_finite() {
            "#94a3b8"
        } else if residual_m.abs() < 1.5 {
            "#15803d"
        } else if residual_m.abs() < 4.0 {
            "#b45309"
        } else {
            "#9f1239"
        };

        let _ = writeln!(
            sat_rays,
            "<line class=\"sat-ray\" data-prn=\"G{prn:02}\" x1=\"190\" y1=\"190\" x2=\"{sx:.1}\" y2=\"{sy:.1}\" stroke=\"{ray_color}\" stroke-width=\"1.2\" stroke-opacity=\"0.55\" stroke-dasharray=\"3 3\"/>",
            prn = sat.prn
        );

        let _ = writeln!(
            sat_svg_nodes,
            "<g class=\"sat-node\" transform=\"translate({sx:.1},{sy:.1})\" \
             data-prn=\"G{prn:02}\" data-el=\"{el_deg:.1}\" data-az=\"{az_deg:.1}\" \
             data-alt=\"{alt_km:.0}\" data-res=\"{res_str}\" data-clk=\"{clock_us:+.2}\">\
             <g transform=\"rotate({angle_deg:.1})\">\
             <rect x=\"-16\" y=\"-3.2\" width=\"10\" height=\"6.4\" rx=\"1\" fill=\"#2a5c8a\" stroke=\"#1b2a36\" stroke-width=\"0.9\"/>\
             <line x1=\"-11\" y1=\"-3.2\" x2=\"-11\" y2=\"3.2\" stroke=\"#a8c8e8\" stroke-width=\"0.6\"/>\
             <rect x=\"6\" y=\"-3.2\" width=\"10\" height=\"6.4\" rx=\"1\" fill=\"#2a5c8a\" stroke=\"#1b2a36\" stroke-width=\"0.9\"/>\
             <line x1=\"11\" y1=\"-3.2\" x2=\"11\" y2=\"3.2\" stroke=\"#a8c8e8\" stroke-width=\"0.6\"/>\
             <rect x=\"-5.5\" y=\"-4.5\" width=\"11\" height=\"9\" rx=\"1.2\" fill=\"#f0e6d2\" stroke=\"#1b2a36\" stroke-width=\"1.1\"/>\
             <path d=\"M-3,4.5 Q0,8.5 3,4.5\" fill=\"none\" stroke=\"#1b2a36\" stroke-width=\"1.1\"/>\
             <circle cx=\"0\" cy=\"0\" r=\"1.6\" fill=\"#b45309\"/>\
             </g>\
             <text x=\"0\" y=\"-17\" text-anchor=\"middle\" class=\"sat-lbl\">G{prn:02}</text>\
             </g>",
            prn = sat.prn
        );

        let _ = writeln!(
            sat_table_rows,
            "<tr class=\"sat-row\" data-prn=\"G{prn:02}\"><td class=\"prn\">G{prn:02}</td><td>{el_deg:.1}&deg;</td><td>{az_deg:.1}&deg;</td><td><span class=\"res-dot\" style=\"background:{ray_color}\"></span>{res_str}</td><td>{clock_us:+.2} &micro;s</td></tr>",
            prn = sat.prn
        );
    }

    let mut compass_ticks = String::new();
    for deg in (0..360).step_by(15) {
        let rad = (deg as f64).to_radians();
        let is_cardinal = deg % 90 == 0;
        let is_major = deg % 30 == 0;
        let r_in = 142.0_f64;
        let r_out = if is_major { 149.0 } else { 146.0 };
        let x1 = 190.0 + r_in * rad.sin();
        let y1 = 190.0 - r_in * rad.cos();
        let x2 = 190.0 + r_out * rad.sin();
        let y2 = 190.0 - r_out * rad.cos();
        let stroke = if is_major { "#1b2a36" } else { "#8b949e" };
        let sw = if is_major { 1.1 } else { 0.8 };
        let _ = writeln!(
            compass_ticks,
            "<line x1=\"{x1:.1}\" y1=\"{y1:.1}\" x2=\"{x2:.1}\" y2=\"{y2:.1}\" stroke=\"{stroke}\" stroke-width=\"{sw}\"/>"
        );
        if is_major && !is_cardinal {
            let r_lbl = 161.0_f64;
            let lx = 190.0 + r_lbl * rad.sin();
            let ly = 190.0 - r_lbl * rad.cos() + 3.2;
            let _ = writeln!(
                compass_ticks,
                "<text x=\"{lx:.1}\" y=\"{ly:.1}\" text-anchor=\"middle\" font-family=\"Consolas,monospace\" font-size=\"9.5\" fill=\"#52616e\">{deg}&deg;</text>"
            );
        }
    }

    let mut templates_html = String::new();
    let mut initial_view = &views[0];
    for v in views {
        if v.id == initial_mode {
            initial_view = v;
        }
        let _ = writeln!(
            templates_html,
            "<template id=\"kpi-{}\">{}</template><template id=\"enu-{}\">{}</template>",
            v.id, v.kpi_html, v.id, v.enu_svg
        );
    }
    let active_mode = initial_view.id;
    let kpi_html = &initial_view.kpi_html;
    let enu_svg = &initial_view.enu_svg;
    let escaped_label = html_escape(station_label);

    let html = format!(
        r##"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>{escaped_label}</title>
<style>
  :root {{
    --paper: #f4f0e6;
    --sheet: #fcfaf5;
    --ink: #1b2a36;
    --muted: #52616e;
    --rule: #cfc7b4;
    --grid: rgba(27, 42, 54, 0.055);
    --v1: #b45309;
    --v2: #1d4ed8;
    --v3: #15803d;
    --accent: #1d4ed8;
    --danger: #9f1239;
    --danger-bg: #fff1f2;
    --ok: #166534;
    --ok-bg: #f0fdf4;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    color: var(--ink);
    background-color: var(--paper);
    background-image:
      linear-gradient(to right, var(--grid) 1px, transparent 1px),
      linear-gradient(to bottom, var(--grid) 1px, transparent 1px);
    background-size: 28px 28px;
    font-family: "Trebuchet MS", "Gill Sans", "Segoe UI", sans-serif;
    line-height: 1.45;
  }}
  .backdrop {{
    position: fixed;
    inset: 0;
    width: 100%;
    height: 100%;
    pointer-events: none;
    z-index: 0;
    opacity: 0.24;
  }}
  .wrap {{
    position: relative;
    z-index: 1;
    max-width: 1120px;
    margin: 28px auto 48px;
    padding: 0 20px;
  }}
  header {{
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: flex-end;
    gap: 16px;
    padding-bottom: 16px;
    border-bottom: 2px solid var(--ink);
  }}
  h1 {{
    margin: 0;
    font-family: "Palatino Linotype", "Book Antiqua", Palatino, Georgia, serif;
    font-size: 30px;
    font-weight: 700;
    letter-spacing: 0.01em;
  }}
  .sub {{
    margin-top: 4px;
    color: var(--muted);
    font-size: 13px;
    font-family: "Consolas", "Lucida Console", monospace;
  }}
  .mode-bar {{
    display: inline-flex;
    gap: 10px;
    align-items: center;
    padding: 6px;
    background: #e8e1d2;
    border: 1.5px solid #bfb6a2;
    border-radius: 6px;
    box-shadow: inset 0 1px 3px rgba(27, 42, 54, 0.12);
  }}
  .mode-btn {{
    appearance: none;
    position: relative;
    display: inline-flex;
    align-items: center;
    gap: 8px;
    border: 2px solid var(--ink);
    background: #fcfaf5;
    color: var(--ink);
    padding: 11px 24px;
    border-radius: 5px;
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 16px;
    font-weight: 700;
    letter-spacing: 0.08em;
    cursor: pointer;
    box-shadow: 3px 3px 0 rgba(27, 42, 54, 0.22);
    transition: transform 0.12s ease, box-shadow 0.12s ease, background 0.15s ease, border-color 0.15s ease;
  }}
  .mode-btn::before {{
    content: "";
    width: 10px;
    height: 10px;
    border-radius: 50%;
    flex-shrink: 0;
  }}
  .mode-btn[data-mode="v1"]::before {{ background: var(--v1); }}
  .mode-btn[data-mode="v2"]::before {{ background: var(--v2); }}
  .mode-btn[data-mode="v3"]::before {{ background: var(--v3); }}
  .mode-btn:hover:not(.active):not(:disabled) {{
    transform: translate(-1px, -1px);
    box-shadow: 4px 4px 0 rgba(27, 42, 54, 0.28);
    background: #fff;
  }}
  .mode-btn.active {{
    color: #fff;
    border-color: var(--ink);
    transform: translate(1px, 1px);
    box-shadow: 1px 1px 0 rgba(27, 42, 54, 0.35);
  }}
  .mode-btn.active::before {{ background: #fff; }}
  .mode-btn.active[data-mode="v1"] {{ background: var(--v1); }}
  .mode-btn.active[data-mode="v2"] {{ background: var(--v2); }}
  .mode-btn.active[data-mode="v3"] {{ background: var(--v3); }}
  .mode-note {{
    margin: 16px 0 22px;
    padding: 16px 20px;
    display: flex;
    align-items: center;
    gap: 16px;
    background: color-mix(in srgb, var(--accent) 9%, #fcfaf5);
    border: 1.5px solid color-mix(in srgb, var(--accent) 35%, var(--rule));
    border-left: 7px solid var(--accent);
    border-radius: 5px;
    box-shadow: 4px 4px 0 rgba(27, 42, 54, 0.08);
    font-family: "Palatino Linotype", "Book Antiqua", Palatino, Georgia, serif;
    font-size: 18px;
    font-weight: 600;
    line-height: 1.4;
    color: var(--ink);
    transition: background 0.18s ease, border-color 0.18s ease;
  }}
  .mode-pill {{
    flex: 0 0 auto;
    padding: 4px 11px;
    border-radius: 4px;
    background: var(--accent);
    color: #fff;
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 14px;
    font-weight: 700;
    letter-spacing: 0.08em;
    box-shadow: 2px 2px 0 rgba(27, 42, 54, 0.18);
  }}
  @media (max-width: 600px) {{
    .mode-note {{ font-size: 16px; padding: 13px 15px; flex-direction: column; align-items: flex-start; gap: 10px; }}
  }}
  .kpis {{
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 14px;
    margin-bottom: 20px;
  }}
  @media (max-width: 760px) {{
    .kpis {{ grid-template-columns: repeat(2, 1fr); }}
  }}
  @media (max-width: 500px) {{
    .kpis {{ grid-template-columns: 1fr; }}
  }}
  .kpi {{
    display: flex;
    align-items: center;
    gap: 14px;
    background: var(--sheet);
    border: 1px solid var(--rule);
    border-left: 4px solid var(--accent);
    padding: 16px 18px;
    border-radius: 4px;
    box-shadow: 0 2px 6px rgba(27, 42, 54, 0.04);
  }}
  .kpi-ico {{
    flex: 0 0 54px;
    width: 54px;
    height: 54px;
    border: 1px dashed var(--rule);
    border-radius: 4px;
    background: #f7f4ed;
    display: flex;
    align-items: center;
    justify-content: center;
  }}
  .kpi-ico svg {{
    width: 46px;
    height: 46px;
    stroke: var(--ink);
    fill: none;
    stroke-width: 1.3;
    stroke-linecap: round;
    stroke-linejoin: round;
  }}
  .kpi-body {{ min-width: 0; }}
  .kpi .k {{
    display: block;
    font-size: 12px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.08em;
    color: var(--muted);
  }}
  .kpi .v {{
    display: block;
    margin-top: 4px;
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 24px;
    font-weight: 700;
    font-variant-numeric: tabular-nums;
    white-space: nowrap;
  }}
  .grid {{
    display: grid;
    grid-template-columns: 1fr;
    gap: 18px;
    margin-bottom: 18px;
  }}
  .card {{
    background: var(--sheet);
    border: 1px solid var(--rule);
    border-radius: 4px;
    padding: 16px 18px;
    box-shadow: 0 2px 6px rgba(27, 42, 54, 0.04);
  }}
  .card h2 {{
    margin: 0 0 10px;
    font-family: "Palatino Linotype", "Book Antiqua", Palatino, Georgia, serif;
    font-size: 18px;
    border-bottom: 1px solid var(--rule);
    padding-bottom: 6px;
  }}
  .sky-grid {{
    display: grid;
    grid-template-columns: minmax(360px, 470px) 1fr;
    gap: 24px;
    align-items: center;
  }}
  @media (max-width: 900px) {{
    .sky-grid {{ grid-template-columns: 1fr; }}
  }}
  .sky-col {{ display: flex; flex-direction: column; align-items: center; }}
  .sky-wrap {{ position: relative; display: flex; justify-content: center; width: 100%; }}
  .sky-wrap svg {{ width: min(100%, 460px); height: auto; display: block; }}
  .sat-node {{ cursor: pointer; transition: opacity 0.15s ease; }}
  .sat-node.dim {{ opacity: 0.3; }}
  .sat-node.hl circle {{ r: 2.5; }}
  .sat-node.hl rect {{ stroke-width: 1.5; }}
  .sat-ray {{ transition: stroke-opacity 0.15s ease, stroke-width 0.15s ease; }}
  .sat-ray.dim {{ stroke-opacity: 0.12; }}
  .sat-ray.hl {{ stroke-opacity: 0.95; stroke-width: 2.3; }}
  .sat-lbl {{
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 11px;
    font-weight: 700;
    fill: var(--ink);
    paint-order: stroke;
    stroke: #f7f4ed;
    stroke-width: 3px;
    stroke-linejoin: round;
  }}
  .sat-row {{ cursor: pointer; transition: background 0.12s ease; }}
  .sat-row:hover, .sat-row.hl {{ background: rgba(29, 78, 216, 0.08); }}
  .res-dot {{ display: inline-block; width: 8px; height: 8px; border-radius: 50%; margin-right: 7px; vertical-align: middle; }}
  #sat-tip {{
    position: fixed;
    display: none;
    pointer-events: none;
    z-index: 50;
    background: #ffffff;
    border: 1.5px solid var(--ink);
    border-radius: 4px;
    padding: 8px 10px;
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 12px;
    box-shadow: 0 4px 14px rgba(0, 0, 0, 0.12);
    white-space: nowrap;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 15px;
    font-variant-numeric: tabular-nums;
  }}
  th {{
    text-align: left;
    padding: 10px 12px;
    border-bottom: 2px solid var(--ink);
    color: var(--muted);
    font-size: 12.5px;
    text-transform: uppercase;
    letter-spacing: 0.06em;
  }}
  td {{
    padding: 10px 12px;
    border-bottom: 1px solid #e7e1d4;
  }}
  td.prn {{ font-weight: 700; color: var(--accent); }}
  .loader-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
    gap: 12px;
    margin-bottom: 12px;
  }}
  label {{
    display: block;
    font-size: 12px;
    font-weight: 700;
    margin-bottom: 4px;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.05em;
  }}
  input[type="file"], select {{
    width: 100%;
    padding: 7px 8px;
    border: 1px solid var(--rule);
    border-radius: 3px;
    background: #fff;
    font-family: "Trebuchet MS", "Segoe UI", sans-serif;
    font-size: 13px;
  }}
  .action-btn {{
    border: 1.5px solid var(--ink);
    background: var(--ink);
    color: #fff;
    padding: 8px 16px;
    border-radius: 4px;
    font-size: 13px;
    font-weight: 700;
    cursor: pointer;
  }}
  .action-btn:hover {{ opacity: 0.9; }}
  .status {{
    margin-top: 12px;
    padding: 12px 14px;
    border-radius: 4px;
    font-size: 13px;
    display: none;
  }}
  .status.error {{
    display: block;
    background: var(--danger-bg);
    border: 1.5px solid var(--danger);
    color: var(--danger);
  }}
  .status.ok {{
    display: block;
    background: var(--ok-bg);
    border: 1.5px solid var(--ok);
    color: var(--ok);
  }}
  .cmd {{
    margin-top: 8px;
    padding: 8px 10px;
    background: #fff;
    border: 1px dashed var(--rule);
    font-family: "Consolas", "Lucida Console", monospace;
    font-size: 12px;
    overflow-x: auto;
    color: var(--ink);
  }}
  .enu-svg {{ width: 100%; height: auto; display: block; }}
  .legend {{
    display: flex;
    gap: 20px;
    font-size: 15px;
    font-weight: 700;
    margin-top: 10px;
    color: var(--ink);
  }}
  .sw {{ display: inline-block; width: 16px; height: 4px; vertical-align: middle; margin-right: 7px; border-radius: 2px; }}
  a {{ color: inherit; font-weight: 700; }}
</style>
</head>
<body>
<svg class="backdrop" viewBox="0 0 1200 800" preserveAspectRatio="xMidYMid slice" xmlns="http://www.w3.org/2000/svg">
  <g fill="none" stroke="#4c5d6b" stroke-linecap="round">
    <circle cx="980" cy="180" r="170" stroke-width="1.4" stroke-dasharray="4 5"/>
    <ellipse cx="980" cy="180" rx="170" ry="58" stroke-width="1"/>
    <ellipse cx="980" cy="180" rx="170" ry="118" stroke-width="0.9"/>
    <ellipse cx="980" cy="180" rx="60" ry="170" stroke-width="1"/>
    <ellipse cx="980" cy="180" rx="120" ry="170" stroke-width="0.9"/>
    <ellipse cx="980" cy="180" rx="280" ry="96" transform="rotate(-24 980 180)" stroke-width="1.1" stroke-dasharray="7 5"/>
    <ellipse cx="980" cy="180" rx="300" ry="110" transform="rotate(34 980 180)" stroke-width="1" stroke-dasharray="3 6"/>
    <line x1="80" y1="620" x2="380" y2="390" stroke-width="0.8" stroke-dasharray="3 4"/>
    <line x1="80" y1="620" x2="720" y2="230" stroke-width="0.8" stroke-dasharray="3 4"/>
    <g transform="translate(150,150) rotate(-18)" stroke-width="1.2">
      <rect x="-34" y="-8" width="22" height="16"/>
      <rect x="12" y="-8" width="22" height="16"/>
      <rect x="-10" y="-10" width="20" height="20"/>
      <path d="M-6,10 Q0,18 6,10"/>
    </g>
    <g transform="translate(755,80) rotate(22) scale(0.72)" stroke-width="1.2">
      <rect x="-34" y="-8" width="22" height="16"/>
      <rect x="12" y="-8" width="22" height="16"/>
      <rect x="-10" y="-10" width="20" height="20"/>
      <path d="M-6,10 Q0,18 6,10"/>
    </g>
    <path d="M120 710 L140 650 L160 710 M128 690 L152 690" stroke-width="1"/>
  </g>
</svg>

<div id="sat-tip"></div>

<div class="wrap">
  <header>
    <div>
      <h1>{escaped_label}</h1>
      <div class="sub">{:.5}&deg;N, {:.5}&deg;E &middot; {:.1} m &middot; {epochs_total} epochs</div>
    </div>
    <div class="mode-bar" role="tablist" aria-label="Positioning mode">
      <button class="mode-btn" data-mode="v1" type="button">V1</button>
      <button class="mode-btn" data-mode="v2" type="button">V2</button>
      <button class="mode-btn" data-mode="v3" type="button">V3</button>
    </div>
  </header>

  <div class="mode-note" id="mode-note"><span class="mode-pill" id="mode-pill"></span><span id="mode-text"></span></div>
  <section class="kpis" id="kpi-strip">{kpi_html}</section>

  <section class="grid">
    <div class="card">
      <div id="enu-plot">{enu_svg}</div>
      <div class="legend">
        <span><i class="sw" style="background:#b45309"></i>East</span>
        <span><i class="sw" style="background:#1d4ed8"></i>North</span>
        <span><i class="sw" style="background:#15803d"></i>Up</span>
      </div>
    </div>

    <div class="card">
      <div class="sky-grid">
        <div class="sky-col">
          <div class="sky-wrap">
            <svg viewBox="0 0 380 380" width="460" height="460" xmlns="http://www.w3.org/2000/svg">
              <defs>
                <radialGradient id="skyGrad" cx="50%" cy="50%" r="50%">
                  <stop offset="0%" stop-color="#fcfaf5"/>
                  <stop offset="72%" stop-color="#f4efe3"/>
                  <stop offset="100%" stop-color="#e9e1cf"/>
                </radialGradient>
              </defs>
              <circle cx="190" cy="190" r="142" fill="url(#skyGrad)"/>
              <circle cx="190" cy="190" r="134.1" fill="none" stroke="rgba(27,42,54,0.08)" stroke-width="15.8"/>
              <circle cx="190" cy="190" r="126.2" fill="none" stroke="#b9b09c" stroke-width="0.9" stroke-dasharray="3 3"/>
              <circle cx="190" cy="190" r="142" fill="none" stroke="#1b2a36" stroke-width="1.5"/>
              <circle cx="190" cy="190" r="95" fill="none" stroke="#c0b69f" stroke-width="1" stroke-dasharray="4 4"/>
              <circle cx="190" cy="190" r="47" fill="none" stroke="#c0b69f" stroke-width="1" stroke-dasharray="4 4"/>
              <line x1="48" y1="190" x2="332" y2="190" stroke="#c8bfa9" stroke-width="1"/>
              <line x1="190" y1="48" x2="190" y2="332" stroke="#c8bfa9" stroke-width="1"/>
              {compass_ticks}
              <text x="190" y="25" text-anchor="middle" font-family="Palatino,Georgia,serif" font-size="15" font-weight="700" fill="#1b2a36">N</text>
              <text x="357" y="195" text-anchor="middle" font-family="Palatino,Georgia,serif" font-size="15" font-weight="700" fill="#1b2a36">E</text>
              <text x="190" y="366" text-anchor="middle" font-family="Palatino,Georgia,serif" font-size="15" font-weight="700" fill="#1b2a36">S</text>
              <text x="23" y="195" text-anchor="middle" font-family="Palatino,Georgia,serif" font-size="15" font-weight="700" fill="#1b2a36">W</text>
              <text x="195" y="146" font-family="Consolas,monospace" font-size="10.5" fill="#52616e">60&deg;</text>
              <text x="195" y="98" font-family="Consolas,monospace" font-size="10.5" fill="#52616e">30&deg;</text>
              <text x="195" y="62" font-family="Consolas,monospace" font-size="9" fill="#6b7280">10&deg;</text>
              {sat_rays}
              <circle cx="190" cy="190" r="3.4" fill="#1b2a36"/>
              {sat_svg_nodes}
            </svg>
          </div>
        </div>
        <div class="sky-table-wrap">
          <table>
            <thead><tr><th>PRN</th><th>Elev</th><th>Azim</th><th>Residual</th><th>Clock</th></tr></thead>
            <tbody>{sat_table_rows}</tbody>
          </table>
        </div>
      </div>
    </div>
  </section>

  <section class="card">
    <div class="loader-grid">
      <div>
        <label for="obs-file">Observation file</label>
        <input id="obs-file" type="file" accept=".rnx,.obs,.26o,.25o,.24o,.o,.txt" />
      </div>
      <div>
        <label for="nav-file">Orbit BRDC file</label>
        <input id="nav-file" type="file" accept=".rnx,.nav,.26n,.25n,.n" />
      </div>
      <div>
        <label for="device-mode">Device profile</label>
        <select id="device-mode">
          <option value="station">Geodetic station</option>
          <option value="phone">Smartphone L1/L5 log</option>
          <option value="other">Other rover / embedded</option>
        </select>
      </div>
    </div>
    <button class="action-btn" id="check-btn" type="button">Check files &amp; build command</button>
    <div class="status" id="file-status"></div>
  </section>
</div>
{templates_html}
<script>
(() => {{
  const MODE_INFO = {{
    v1: {{ color: "#b45309", flag: "--v1", text: "V1 runs bare GPS L1 SPP with no atmosphere, Sagnac, or relativity corrections." }},
    v2: {{ color: "#1d4ed8", flag: "--v2", text: "V2 runs full physics WLS with Sagnac, relativity, Saastamoinen troposphere, and dual-frequency L1/L2." }},
    v3: {{ color: "#15803d", flag: "--v3", text: "V3 runs the 8-state EKF with Doppler velocity, Joseph covariance update, and Klobuchar L1." }},
  }};

  let activeMode = "{active_mode}";
  const btns = document.querySelectorAll(".mode-btn");
  const notePill = document.getElementById("mode-pill");
  const noteText = document.getElementById("mode-text");

  const kpiStrip = document.getElementById("kpi-strip");
  const enuPlot = document.getElementById("enu-plot");

  function setMode(m) {{
    activeMode = m;
    document.documentElement.style.setProperty("--accent", MODE_INFO[m].color);
    btns.forEach(b => b.classList.toggle("active", b.dataset.mode === m));
    notePill.textContent = m.toUpperCase();
    noteText.textContent = MODE_INFO[m].text;
    const kpiTpl = document.getElementById("kpi-" + m);
    const enuTpl = document.getElementById("enu-" + m);
    if (kpiTpl) kpiStrip.innerHTML = kpiTpl.innerHTML;
    if (enuTpl) enuPlot.innerHTML = enuTpl.innerHTML;
  }}
  btns.forEach(b => {{
    if (!document.getElementById("kpi-" + b.dataset.mode)) {{
      b.disabled = true;
      b.style.opacity = "0.4";
      b.style.cursor = "not-allowed";
      return;
    }}
    b.addEventListener("click", () => setMode(b.dataset.mode));
  }});
  setMode(activeMode);

  const tip = document.getElementById("sat-tip");
  const satNodes = document.querySelectorAll(".sat-node");
  const satRays = document.querySelectorAll(".sat-ray");
  const satRows = document.querySelectorAll(".sat-row");

  function highlightPrn(prn) {{
    satNodes.forEach(n => {{
      const match = n.dataset.prn === prn;
      n.classList.toggle("hl", match);
      n.classList.toggle("dim", Boolean(prn) && !match);
    }});
    satRays.forEach(r => {{
      const match = r.dataset.prn === prn;
      r.classList.toggle("hl", match);
      r.classList.toggle("dim", Boolean(prn) && !match);
    }});
    satRows.forEach(row => {{
      row.classList.toggle("hl", row.dataset.prn === prn);
    }});
  }}

  satNodes.forEach(node => {{
    node.addEventListener("mousemove", ev => {{
      highlightPrn(node.dataset.prn);
      tip.style.display = "block";
      tip.style.left = (ev.clientX + 14) + "px";
      tip.style.top = (ev.clientY + 14) + "px";
      tip.innerHTML =
        "<strong>" + node.dataset.prn + "</strong><br>" +
        "Elev: " + node.dataset.el + "&deg;<br>" +
        "Azim: " + node.dataset.az + "&deg;<br>" +
        "Alt: " + node.dataset.alt + " km<br>" +
        "Res: " + node.dataset.res;
    }});
    node.addEventListener("mouseleave", () => {{
      highlightPrn(null);
      tip.style.display = "none";
    }});
  }});

  satRows.forEach(row => {{
    row.addEventListener("mouseenter", () => highlightPrn(row.dataset.prn));
    row.addEventListener("mouseleave", () => highlightPrn(null));
  }});

  function dayOfYear(y, m, d) {{
    const start = Date.UTC(y, 0, 1);
    const cur = Date.UTC(y, m - 1, d);
    return Math.floor((cur - start) / 86400000) + 1;
  }}

  function parseHeaderInfo(text) {{
    const lines = text.split(/\r?\n/);
    const info = {{ isObs: false, isNav: false, gpsObs: [], firstDate: null, hasGpsa: false, hasGpsb: false, hasApprox: false }};
    for (const line of lines) {{
      if (line.includes("END OF HEADER")) break;
      const lbl = line.slice(60).trim();
      if (lbl === "RINEX VERSION / TYPE") {{
        if (line.includes("OBSERVATION DATA")) info.isObs = true;
        if (line.includes("NAV DATA") || line.includes("NAVIGATION DATA")) info.isNav = true;
      }}
      if (lbl === "APPROX POSITION XYZ") {{
        const vals = line.slice(0, 60).trim().split(/\s+/).map(Number);
        if (vals.length === 3 && Math.hypot(vals[0], vals[1], vals[2]) > 1000000) info.hasApprox = true;
      }}
      if (lbl === "SYS / # / OBS TYPES" && line.startsWith("G")) {{
        info.gpsObs.push(...line.slice(6, 60).trim().split(/\s+/).filter(Boolean));
      }}
      if (lbl === "TIME OF FIRST OBS") {{
        const p = line.slice(0, 43).trim().split(/\s+/).map(Number);
        if (p.length >= 3 && !p.some(Number.isNaN)) {{
          info.firstDate = {{ y: p[0], m: p[1], d: p[2], h: p[3] || 0, doy: String(dayOfYear(p[0], p[1], p[2])).padStart(3, "0") }};
        }}
      }}
      if (lbl === "IONOSPHERIC CORR") {{
        if (line.startsWith("GPSA")) info.hasGpsa = true;
        if (line.startsWith("GPSB")) info.hasGpsb = true;
      }}
    }}
    return info;
  }}

  function extractNavDateFromName(name) {{
    const m = name.match(/(\d{{4}})(\d{{3}})\d{{4}}/);
    if (!m) return null;
    return {{ y: Number(m[1]), doy: m[2] }};
  }}

  document.getElementById("check-btn").addEventListener("click", async () => {{
    const status = document.getElementById("file-status");
    const obsFile = document.getElementById("obs-file").files[0];
    const navFile = document.getElementById("nav-file").files[0];
    const device = document.getElementById("device-mode").value;
    const errors = [];
    const notes = [];

    if (!obsFile) errors.push("Missing observation file. Choose a RINEX .rnx, .obs, or .26o file.");
    if (!navFile) errors.push("Missing BRDC orbit file. Download the matching UTC day from https://igs.bkg.bund.de/root_ftp/IGS/BRDC/");

    if (obsFile && navFile) {{
      const obsHead = await obsFile.slice(0, 65536).text();
      const navHead = await navFile.slice(0, 65536).text();
      const obs = parseHeaderInfo(obsHead);
      const nav = parseHeaderInfo(navHead);

      if (!obs.isObs) errors.push("Observation file header is missing RINEX OBSERVATION DATA.");
      if (!nav.isNav) errors.push("Orbit file header is missing RINEX NAV DATA.");

      if (obs.firstDate) {{
        const brdcUrl = "https://igs.bkg.bund.de/root_ftp/IGS/BRDC/" + obs.firstDate.y + "/" + obs.firstDate.doy + "/";
        const navDate = extractNavDateFromName(navFile.name);
        if (navDate && (navDate.y !== obs.firstDate.y || navDate.doy !== obs.firstDate.doy)) {{
          errors.push(
            "Date mismatch. Observation starts on " + obs.firstDate.y + " DOY " + obs.firstDate.doy +
            " at " + String(obs.firstDate.h).padStart(2, "0") + ":00 UTC, but BRDC file is " +
            navDate.y + " DOY " + navDate.doy + ". Download BRDC00IGS_R_" + obs.firstDate.y +
            obs.firstDate.doy + "0000_01D_MN.rnx.gz from <a href=\"" + brdcUrl + "\" target=\"_blank\">" + brdcUrl + "</a>"
          );
        }}
        if (activeMode === "v2" && !obs.gpsObs.some(c => c.startsWith("C2"))) {{
          errors.push("V2 requires GPS L2 pseudorange observations, but this file does not list C2W/C2L/C2X/C2S/C2P. Use V1 or V3 for L1-only or phone logs.");
        }}
        if (activeMode === "v3" && !obs.gpsObs.includes("D1C")) {{
          notes.push("D1C Doppler is absent; V3 will run pseudorange-only updates.");
        }}
        if ((!nav.hasGpsa || !nav.hasGpsb) && activeMode !== "v2") {{
          notes.push("GPSA/GPSB Klobuchar coefficients not found in BRDC header; L1 ionospheric correction will be skipped.");
        }}
        if (device === "phone" && !obs.hasApprox) {{
          notes.push("Phone profile selected: --v3 --dynamic will be used.");
        }}
      }} else {{
        errors.push("Missing TIME OF FIRST OBS in observation header.");
      }}

      const presetFlag = activeMode === "v3"
        ? (device === "station" && obs.hasApprox ? " --static" : " --dynamic")
        : "";
      const cmd = "cargo run --release -- data/raw/" + obsFile.name + " data/raw/" + navFile.name + " " + MODE_INFO[activeMode].flag + presetFlag;

      if (errors.length > 0) {{
        status.className = "status error";
        status.innerHTML = "<strong>Validation failed</strong><br>" + errors.join("<br>");
      }} else {{
        status.className = "status ok";
        status.innerHTML = "<strong>Files look compatible.</strong>" +
          (notes.length ? "<br>" + notes.join("<br>") : "") +
          "<div class=\"cmd\">" + cmd + "</div>";
      }}
      return;
    }}

    status.className = "status error";
    status.innerHTML = "<strong>Missing files</strong><br>" + errors.join("<br>");
  }});
}})();
</script>
</body>
</html>"##,
        station_geo.lat_deg(),
        station_geo.lon_deg(),
        station_geo.height_m
    );

    fs::write(path, html)
}

/// Builds KPI cards HTML with geodetic drafting SVG icons from a validation report.
pub fn format_kpi_html(report: &ValidationReport, vel_rmse_3d_mps: Option<f64>) -> String {
    let ico_3d = "<svg viewBox=\"0 0 48 48\"><circle cx=\"24\" cy=\"24\" r=\"15\" stroke-dasharray=\"3 3\"/><ellipse cx=\"24\" cy=\"24\" rx=\"15\" ry=\"6\"/><ellipse cx=\"24\" cy=\"24\" rx=\"6\" ry=\"15\"/><line x1=\"24\" y1=\"24\" x2=\"35\" y2=\"14\" stroke=\"#b45309\" stroke-width=\"1.8\"/><circle cx=\"24\" cy=\"24\" r=\"2.2\" fill=\"#1b2a36\"/><circle cx=\"35\" cy=\"14\" r=\"2\" fill=\"#b45309\"/></svg>";
    let ico_horiz = "<svg viewBox=\"0 0 48 48\"><circle cx=\"24\" cy=\"24\" r=\"15\"/><circle cx=\"24\" cy=\"24\" r=\"9\" stroke-dasharray=\"3 2\"/><circle cx=\"24\" cy=\"24\" r=\"3\" fill=\"#1d4ed8\" stroke=\"#1d4ed8\"/><line x1=\"5\" y1=\"24\" x2=\"43\" y2=\"24\"/><line x1=\"24\" y1=\"5\" x2=\"24\" y2=\"43\"/></svg>";
    let ico_p95 = "<svg viewBox=\"0 0 48 48\"><line x1=\"4\" y1=\"36\" x2=\"44\" y2=\"36\"/><path d=\"M6 36 C12 36, 15 10, 22 10 C29 10, 32 36, 42 36\" fill=\"rgba(29,78,216,0.12)\"/><line x1=\"34\" y1=\"10\" x2=\"34\" y2=\"36\" stroke=\"#b45309\" stroke-width=\"1.8\" stroke-dasharray=\"3 2\"/><text x=\"34\" y=\"8\" text-anchor=\"middle\" font-size=\"7\" fill=\"#b45309\" stroke=\"none\" font-family=\"Consolas,monospace\">95%</text></svg>";
    let ico_max = "<svg viewBox=\"0 0 48 48\"><line x1=\"4\" y1=\"38\" x2=\"44\" y2=\"38\"/><polyline points=\"5,33 11,31 15,28 20,32 25,10 30,29 36,31 43,34\"/><line x1=\"4\" y1=\"10\" x2=\"44\" y2=\"10\" stroke=\"#9f1239\" stroke-dasharray=\"3 2\"/><circle cx=\"25\" cy=\"10\" r=\"2.4\" fill=\"#9f1239\" stroke=\"#9f1239\"/></svg>";
    let ico_pdop = "<svg viewBox=\"0 0 48 48\"><polygon points=\"24,8 8,36 40,36\"/><line x1=\"24\" y1=\"8\" x2=\"24\" y2=\"27\" stroke-dasharray=\"2 2\"/><line x1=\"8\" y1=\"36\" x2=\"24\" y2=\"27\" stroke-dasharray=\"2 2\"/><line x1=\"40\" y1=\"36\" x2=\"24\" y2=\"27\" stroke-dasharray=\"2 2\"/><circle cx=\"24\" cy=\"8\" r=\"2.2\" fill=\"#1b2a36\"/><circle cx=\"8\" cy=\"36\" r=\"2.2\" fill=\"#1b2a36\"/><circle cx=\"40\" cy=\"36\" r=\"2.2\" fill=\"#1b2a36\"/><circle cx=\"24\" cy=\"27\" r=\"2.5\" fill=\"#1d4ed8\" stroke=\"#1d4ed8\"/></svg>";
    let ico_vel = "<svg viewBox=\"0 0 48 48\"><path d=\"M9 32 A16 16 0 1 1 39 32\"/><line x1=\"24\" y1=\"30\" x2=\"34\" y2=\"17\" stroke=\"#15803d\" stroke-width=\"2\"/><circle cx=\"24\" cy=\"30\" r=\"2.6\" fill=\"#1b2a36\"/><line x1=\"11\" y1=\"37\" x2=\"37\" y2=\"37\" stroke-dasharray=\"3 2\"/></svg>";
    let ico_solved = "<svg viewBox=\"0 0 48 48\"><rect x=\"8\" y=\"28\" width=\"5\" height=\"10\" fill=\"#15803d\" stroke=\"#15803d\"/><rect x=\"16\" y=\"22\" width=\"5\" height=\"16\" fill=\"#15803d\" stroke=\"#15803d\"/><rect x=\"24\" y=\"16\" width=\"5\" height=\"22\" fill=\"#15803d\" stroke=\"#15803d\"/><rect x=\"32\" y=\"10\" width=\"5\" height=\"28\" fill=\"#15803d\" stroke=\"#15803d\" opacity=\"0.35\"/><polyline points=\"30,14 34,18 42,8\" stroke=\"#15803d\" stroke-width=\"2.2\"/></svg>";

    let fifth_card = match vel_rmse_3d_mps {
        Some(v) => format!(
            "<div class=\"kpi\"><div class=\"kpi-ico\">{ico_vel}</div><div class=\"kpi-body\"><span class=\"k\">Vel 3D</span><span class=\"v\">{v:.5} m/s</span></div></div>"
        ),
        None => format!(
            "<div class=\"kpi\"><div class=\"kpi-ico\">{ico_pdop}</div><div class=\"kpi-body\"><span class=\"k\">PDOP</span><span class=\"v\">{:.2}</span></div></div>",
            report.mean_pdop
        ),
    };
    format!(
        "<div class=\"kpi\"><div class=\"kpi-ico\">{ico_3d}</div><div class=\"kpi-body\"><span class=\"k\">3D RMSE</span><span class=\"v\">{:.2} m</span></div></div>\
         <div class=\"kpi\"><div class=\"kpi-ico\">{ico_horiz}</div><div class=\"kpi-body\"><span class=\"k\">Horiz RMSE</span><span class=\"v\">{:.2} m</span></div></div>\
         <div class=\"kpi\"><div class=\"kpi-ico\">{ico_p95}</div><div class=\"kpi-body\"><span class=\"k\">P95 3D</span><span class=\"v\">{:.2} m</span></div></div>\
         <div class=\"kpi\"><div class=\"kpi-ico\">{ico_max}</div><div class=\"kpi-body\"><span class=\"k\">Max 3D</span><span class=\"v\">{:.2} m</span></div></div>\
         {fifth_card}\
         <div class=\"kpi\"><div class=\"kpi-ico\">{ico_solved}</div><div class=\"kpi-body\"><span class=\"k\">Solved</span><span class=\"v\">{}/{}</span></div></div>",
        report.rmse_3d_m,
        report.rmse_horizontal_m,
        report.p95_3d_m,
        report.max_3d_m,
        report.epochs_solved,
        report.epochs_total
    )
}

/// Writes a single-mode HTML report for backwards compatibility.
pub fn write_html_report(
    path: &Path,
    station_label: &str,
    phase_label: &str,
    records: &[EpochRecord],
    reference: Option<&ReferencePoint>,
    report: Option<&ValidationReport>,
) -> io::Result<()> {
    let first = match records.first() {
        Some(rec) => rec,
        None => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cannot generate HTML report from 0 solved epochs",
            ));
        }
    };
    let station_geo = reference.map(|r| r.geo).unwrap_or(first.geodetic);
    let station_ecef = reference.map(|r| r.ecef).unwrap_or(first.solution.pos_ecef);
    let mode_id = detect_active_mode(phase_label);
    let kpi_html = match report {
        Some(rep) => format_kpi_html(rep, None),
        None => format!(
            "<div class=\"kpi\"><span class=\"k\">Solved</span><span class=\"v\">{}</span></div>\
             <div class=\"kpi\"><span class=\"k\">PDOP</span><span class=\"v\">{:.2}</span></div>",
            records.len(),
            first.dop.pdop
        ),
    };
    let view = ModeView {
        id: mode_id,
        kpi_html,
        enu_svg: build_enu_svg(records),
    };
    let epochs_total = report.map(|r| r.epochs_total).unwrap_or(records.len());
    write_comparison_html_report(
        path,
        station_label,
        mode_id,
        station_geo,
        station_ecef,
        &first.solution,
        epochs_total,
        &[view],
    )
}

fn detect_active_mode(phase_label: &str) -> &'static str {
    let upper = phase_label.to_ascii_uppercase();
    if upper.contains("03") || upper.contains("EKF") {
        "v3"
    } else if upper.contains("01") || upper.contains("BARE") {
        "v1"
    } else {
        "v2"
    }
}

fn smooth_series(vals: &[f64], max_points: usize) -> Vec<f64> {
    if vals.len() <= max_points || max_points == 0 {
        return vals.to_vec();
    }
    let bin = vals.len() as f64 / max_points as f64;
    let mut out = Vec::with_capacity(max_points);
    for i in 0..max_points {
        let start = (i as f64 * bin).floor() as usize;
        let end = (((i + 1) as f64 * bin).ceil() as usize).min(vals.len()).max(start + 1);
        let slice = &vals[start..end];
        let avg = slice.iter().sum::<f64>() / (slice.len() as f64);
        out.push(avg);
    }
    out
}

fn format_utc_hhmm(tow_s: f64) -> String {
    let day_s = tow_s.rem_euclid(86_400.0);
    let h = (day_s / 3600.0).floor() as u32;
    let m = ((day_s % 3600.0) / 60.0).floor() as u32;
    format!("{h:02}:{m:02}")
}

/// Builds a smoothed ENU error SVG with UTC X-axis ticks from raw time/error slices.
pub fn build_enu_svg_from_series(times: &[f64], east: &[f64], north: &[f64], up: &[f64]) -> String {
    if east.is_empty() || times.is_empty() {
        return "<p style=\"color:#52616e;font-size:13px;\">No reference coordinates available.</p>".to_string();
    }

    let east_s = smooth_series(&east, 120);
    let north_s = smooth_series(&north, 120);
    let up_s = smooth_series(&up, 120);

    let max_abs = east_s
        .iter()
        .chain(north_s.iter())
        .chain(up_s.iter())
        .copied()
        .map(f64::abs)
        .fold(0.0_f64, f64::max)
        .max(1.0);
    let scale_max = (max_abs * 1.15).ceil();

    let width = 960.0_f64;
    let height = 360.0_f64;
    let pad_l = 70.0_f64;
    let pad_r = 22.0_f64;
    let pad_t = 20.0_f64;
    let pad_b = 42.0_f64;
    let plot_h = height - pad_t - pad_b;
    let mid_y = pad_t + plot_h * 0.5;
    let half_h = plot_h * 0.5;
    let inner_w = width - pad_l - pad_r;

    let make_line = |vals: &[f64]| -> String {
        let denom = (vals.len().saturating_sub(1)).max(1) as f64;
        let mut pts = String::with_capacity(vals.len() * 12);
        for (i, &v) in vals.iter().enumerate() {
            let x = pad_l + (i as f64 / denom) * inner_w;
            let y = mid_y - (v / scale_max).clamp(-1.0, 1.0) * half_h;
            if i > 0 {
                pts.push(' ');
            }
            let _ = write!(pts, "{x:.1},{y:.1}");
        }
        pts
    };

    let mut x_ticks = String::new();
    let tick_count = 6usize;
    for t in 0..=tick_count {
        let frac = t as f64 / tick_count as f64;
        let x = pad_l + frac * inner_w;
        let idx = ((frac * (times.len().saturating_sub(1)) as f64).round() as usize).min(times.len() - 1);
        let lbl = format_utc_hhmm(times[idx]);
        let _ = write!(
            x_ticks,
            "<line x1=\"{x:.1}\" y1=\"{pad_t}\" x2=\"{x:.1}\" y2=\"{}\" stroke=\"#e5dfd0\" stroke-width=\"1\"/>\
             <line x1=\"{x:.1}\" y1=\"{}\" x2=\"{x:.1}\" y2=\"{}\" stroke=\"#1b2a36\" stroke-width=\"1.2\"/>\
             <text x=\"{x:.1}\" y=\"{}\" text-anchor=\"middle\" font-family=\"Consolas,monospace\" font-size=\"13\" fill=\"#52616e\">{lbl}</text>",
            pad_t + plot_h,
            pad_t + plot_h,
            pad_t + plot_h + 6.0,
            pad_t + plot_h + 23.0,
        );
    }

    let q_y_top = mid_y - half_h * 0.5;
    let q_y_bot = mid_y + half_h * 0.5;
    let half_val = scale_max * 0.5;

    format!(
        "<svg class=\"enu-svg\" viewBox=\"0 0 {width} {height}\" xmlns=\"http://www.w3.org/2000/svg\">\
         <rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{inner_w}\" height=\"{plot_h}\" fill=\"#f7f4ed\" stroke=\"#b9b09c\" stroke-width=\"1\"/>\
         {x_ticks}\
         <line x1=\"{pad_l}\" y1=\"{q_y_top:.1}\" x2=\"{}\" y2=\"{q_y_top:.1}\" stroke=\"#e5dfd0\" stroke-width=\"1\"/>\
         <line x1=\"{pad_l}\" y1=\"{q_y_bot:.1}\" x2=\"{}\" y2=\"{q_y_bot:.1}\" stroke=\"#e5dfd0\" stroke-width=\"1\"/>\
         <line x1=\"{pad_l}\" y1=\"{mid_y:.1}\" x2=\"{}\" y2=\"{mid_y:.1}\" stroke=\"#64748b\" stroke-width=\"1\" stroke-dasharray=\"4 4\"/>\
         <text x=\"62\" y=\"{}\" text-anchor=\"end\" font-family=\"Consolas,monospace\" font-size=\"13\" fill=\"#52616e\">+{scale_max:.0} m</text>\
         <text x=\"62\" y=\"{}\" text-anchor=\"end\" font-family=\"Consolas,monospace\" font-size=\"13\" fill=\"#52616e\">+{half_val:.1} m</text>\
         <text x=\"62\" y=\"{}\" text-anchor=\"end\" font-family=\"Consolas,monospace\" font-size=\"13\" fill=\"#1b2a36\" font-weight=\"700\">0 m</text>\
         <text x=\"62\" y=\"{}\" text-anchor=\"end\" font-family=\"Consolas,monospace\" font-size=\"13\" fill=\"#52616e\">-{half_val:.1} m</text>\
         <text x=\"62\" y=\"{}\" text-anchor=\"end\" font-family=\"Consolas,monospace\" font-size=\"13\" fill=\"#52616e\">-{scale_max:.0} m</text>\
         <polyline fill=\"none\" stroke=\"#15803d\" stroke-width=\"2.2\" stroke-linejoin=\"round\" stroke-linecap=\"round\" points=\"{}\"/>\
         <polyline fill=\"none\" stroke=\"#1d4ed8\" stroke-width=\"2.2\" stroke-linejoin=\"round\" stroke-linecap=\"round\" points=\"{}\"/>\
         <polyline fill=\"none\" stroke=\"#b45309\" stroke-width=\"2.2\" stroke-linejoin=\"round\" stroke-linecap=\"round\" points=\"{}\"/>\
         </svg>",
        width - pad_r,
        width - pad_r,
        width - pad_r,
        pad_t + 11.0,
        q_y_top + 4.5,
        mid_y + 4.5,
        q_y_bot + 4.5,
        pad_t + plot_h,
        make_line(&up_s),
        make_line(&north_s),
        make_line(&east_s),
    )
}

fn build_enu_svg(records: &[EpochRecord]) -> String {
    let mut times = Vec::new();
    let mut east = Vec::new();
    let mut north = Vec::new();
    let mut up = Vec::new();
    for rec in records {
        if let Some(enu) = rec.enu_error {
            times.push(rec.time.tow());
            east.push(enu.east_m);
            north.push(enu.north_m);
            up.push(enu.up_m);
        }
    }
    build_enu_svg_from_series(&times, &east, &north, &up)
}

fn html_escape(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    for ch in input.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}
