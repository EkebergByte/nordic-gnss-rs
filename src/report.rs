//! Standalone interactive 3D HTML telemetry report generator for `nordic-gnss`.
//!
//! Styled as a minimal, hairline-grid scientific telemetry sheet (zero rounded SaaS cards
//! or pill badges) paired with a true-scale Three.js 3D Earth and camera-distance-scaled
//! pinpoint markers for the ground station and orbiting GPS satellites.

use std::fmt::Write as FmtWrite;
use std::fs;
use std::io;
use std::path::Path;

use crate::constants::WGS84_A;
use crate::coords::{compute_az_el, ecef_to_geodetic, ReferencePoint};
use crate::metrics::{EpochRecord, ValidationReport};

/// Writes a standalone interactive 3D HTML telemetry sheet for a completed positioning run.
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

    let mut sat_js_items = String::new();
    let mut sat_table_rows = String::new();

    for sat in &first.solution.satellites {
        let Ok(sat_geo) = ecef_to_geodetic(sat.pos_ecef) else {
            continue;
        };
        let look = compute_az_el(station_ecef, sat.pos_ecef).ok();
        let (el_deg, az_deg) = look
            .map(|l| (l.el_deg(), l.az_deg()))
            .unwrap_or((f64::NAN, f64::NAN));
        let alt_km = sat_geo.height_m / 1000.0;
        let clock_us = sat.clock_bias_s * 1e6;

        // Exact ECEF -> Three.js SphereGeometry mapping: (X, Z, -Y) / WGS84_A
        let tx = sat.pos_ecef.x / WGS84_A;
        let ty = sat.pos_ecef.z / WGS84_A;
        let tz = -sat.pos_ecef.y / WGS84_A;

        let _ = writeln!(
            sat_js_items,
            "  {{ prn: \"G{:02}\", x: {:.6}, y: {:.6}, z: {:.6} }},",
            sat.prn, tx, ty, tz
        );

        let _ = writeln!(
            sat_table_rows,
            "<tr><td class=\"prn\">G{:02}</td><td>{:>6.2}&deg;, {:>7.2}&deg;</td><td>{:>6.0} km</td><td>{:>5.1}&deg;</td><td>{:>5.1}&deg;</td><td>{:>+7.2} &micro;s</td></tr>",
            sat.prn,
            sat_geo.lat_deg(),
            sat_geo.lon_deg(),
            alt_km,
            el_deg,
            az_deg,
            clock_us
        );
    }

    let st_tx = station_ecef.x / WGS84_A;
    let st_ty = station_ecef.z / WGS84_A;
    let st_tz = -station_ecef.y / WGS84_A;

    let enu_svg = build_enu_svg(records);

    let metrics_grid_html = if let Some(rep) = report {
        format!(
            r##"
      <div class="cell"><div class="k">RMSE 3D</div><div class="v">{:.2}<span class="u">m</span></div><div class="d">Total spatial error</div></div>
      <div class="cell"><div class="k">RMSE EAST</div><div class="v c-east">{:.2}<span class="u">m</span></div><div class="d">Sagnac rotation axis</div></div>
      <div class="cell"><div class="k">RMSE NORTH</div><div class="v c-north">{:.2}<span class="u">m</span></div><div class="d">Meridional axis</div></div>
      <div class="cell"><div class="k">RMSE UP</div><div class="v c-up">{:.2}<span class="u">m</span></div><div class="d">Ellipsoidal altitude</div></div>
      <div class="cell"><div class="k">P95 HORIZ.</div><div class="v">{:.2}<span class="u">m</span></div><div class="d">95% 2D error bound</div></div>
      <div class="cell"><div class="k">MEAN DOP</div><div class="v">{:.2}</div><div class="d">HDOP {:.2} / VDOP {:.2}</div></div>
"##,
            rep.rmse_3d_m,
            rep.rmse_east_m,
            rep.rmse_north_m,
            rep.rmse_up_m,
            rep.p95_horizontal_m,
            rep.mean_pdop,
            rep.mean_hdop,
            rep.mean_vdop
        )
    } else {
        format!(
            r##"
      <div class="cell"><div class="k">EPOCHS SOLVED</div><div class="v">{}</div><div class="d">Cold start (0, 0, 0)</div></div>
      <div class="cell"><div class="k">MEAN PDOP</div><div class="v">{:.2}</div><div class="d">HDOP {:.2} / VDOP {:.2}</div></div>
"##,
            records.len(),
            first.dop.pdop,
            first.dop.hdop,
            first.dop.vdop
        )
    };

    let epochs_total = report.map(|r| r.epochs_total).unwrap_or(records.len());
    let escaped_label = html_escape(station_label);
    let escaped_phase = html_escape(phase_label);

    let html = format!(
        r##"<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>NORDIC-GNSS // {escaped_label}</title>
  <style>
    :root {{
      --bg: #090909;
      --surface: #101010;
      --line: #232323;
      --line-strong: #343434;
      --ink: #f1f1ef;
      --dim: #7c7c78;
      --east: #ff6b2b;
      --north: #5eead4;
      --up: #93c5fd;
    }}
    * {{ box-sizing: border-box; margin: 0; padding: 0; }}
    body {{
      background: var(--bg);
      color: var(--ink);
      font-family: ui-monospace, "Cascadia Mono", "SFMono-Regular", Menlo, Consolas, monospace;
      font-size: 13px;
      line-height: 1.4;
      padding: 24px 28px 36px;
    }}
    .sheet {{
      max-width: 1260px;
      margin: 0 auto;
      border: 1px solid var(--line);
      background: var(--surface);
    }}
    .topbar {{
      display: flex;
      flex-wrap: wrap;
      justify-content: space-between;
      align-items: baseline;
      gap: 12px;
      padding: 16px 20px;
      border-bottom: 1px solid var(--line);
    }}
    .topbar-left {{
      display: flex;
      align-items: baseline;
      gap: 14px;
      flex-wrap: wrap;
    }}
    .brand {{
      font-size: 15px;
      font-weight: 700;
      letter-spacing: 0.08em;
      text-transform: uppercase;
    }}
    .station-id {{
      font-size: 15px;
      color: var(--east);
      font-weight: 700;
      letter-spacing: 0.06em;
    }}
    .meta {{
      font-size: 11px;
      color: var(--dim);
      letter-spacing: 0.04em;
      text-transform: uppercase;
    }}
    .sec-bar {{
      display: flex;
      justify-content: space-between;
      align-items: center;
      padding: 8px 20px;
      border-bottom: 1px solid var(--line);
      background: #0c0c0c;
      font-size: 11px;
      color: var(--dim);
      letter-spacing: 0.08em;
      text-transform: uppercase;
    }}
    .sec-controls {{
      display: flex;
      gap: 6px;
    }}
    .ctrl-btn {{
      background: transparent;
      color: var(--ink);
      border: 1px solid var(--line-strong);
      padding: 3px 9px;
      font-family: inherit;
      font-size: 11px;
      letter-spacing: 0.05em;
      text-transform: uppercase;
      cursor: pointer;
    }}
    .ctrl-btn:hover {{
      border-color: var(--east);
      color: var(--east);
    }}
    .globe-wrap {{
      position: relative;
      width: 100%;
      height: 520px;
      background: #060606;
      border-bottom: 1px solid var(--line);
      overflow: hidden;
    }}
    #globe-canvas {{ width: 100%; height: 100%; display: block; cursor: crosshair; }}
    #labels-layer {{
      position: absolute;
      inset: 0;
      pointer-events: none;
      overflow: hidden;
    }}
    .lbl {{
      position: absolute;
      transform: translate(8px, -50%);
      font-size: 10px;
      font-weight: 700;
      letter-spacing: 0.05em;
      padding: 1px 4px;
      white-space: nowrap;
      user-select: none;
    }}
    .lbl-sat {{
      color: #ffd7c2;
      background: rgba(9, 9, 9, 0.78);
      border-left: 2px solid var(--east);
    }}
    .lbl-station {{
      color: #090909;
      background: var(--north);
      font-weight: 800;
    }}
    .globe-foot {{
      position: absolute;
      bottom: 10px;
      left: 16px;
      font-size: 10px;
      color: var(--dim);
      letter-spacing: 0.05em;
      text-transform: uppercase;
      background: rgba(9, 9, 9, 0.75);
      padding: 2px 6px;
      pointer-events: none;
    }}
    .metrics-strip {{
      display: grid;
      grid-template-columns: repeat(6, 1fr);
      border-bottom: 1px solid var(--line);
    }}
    @media (max-width: 980px) {{
      .metrics-strip {{ grid-template-columns: repeat(3, 1fr); }}
    }}
    @media (max-width: 580px) {{
      .metrics-strip {{ grid-template-columns: repeat(2, 1fr); }}
    }}
    .cell {{
      padding: 16px 18px;
      border-right: 1px solid var(--line);
    }}
    .cell:last-child {{ border-right: none; }}
    .cell .k {{
      font-size: 10px;
      color: var(--dim);
      letter-spacing: 0.09em;
      margin-bottom: 6px;
    }}
    .cell .v {{
      font-size: 24px;
      font-weight: 700;
      letter-spacing: -0.02em;
      font-variant-numeric: tabular-nums;
    }}
    .cell .u {{
      font-size: 13px;
      font-weight: 400;
      color: var(--dim);
      margin-left: 3px;
    }}
    .cell .d {{
      font-size: 11px;
      color: var(--dim);
      margin-top: 4px;
    }}
    .c-east {{ color: var(--east); }}
    .c-north {{ color: var(--north); }}
    .c-up {{ color: var(--up); }}
    .lower-split {{
      display: grid;
      grid-template-columns: 1.25fr 1fr;
    }}
    @media (max-width: 960px) {{
      .lower-split {{ grid-template-columns: 1fr; }}
    }}
    .pane {{
      padding: 18px 20px;
      border-right: 1px solid var(--line);
    }}
    .pane:last-child {{ border-right: none; }}
    .pane-head {{
      display: flex;
      justify-content: space-between;
      align-items: baseline;
      margin-bottom: 12px;
      padding-bottom: 8px;
      border-bottom: 1px solid var(--line);
      font-size: 11px;
      letter-spacing: 0.08em;
      text-transform: uppercase;
    }}
    .legend {{
      display: flex;
      gap: 14px;
      font-size: 10px;
      color: var(--dim);
    }}
    .legend span::before {{
      content: "— ";
      font-weight: 700;
    }}
    .leg-e::before {{ color: var(--east); }}
    .leg-n::before {{ color: var(--north); }}
    .leg-u::before {{ color: var(--up); }}
    table {{
      width: 100%;
      border-collapse: collapse;
      font-size: 12px;
      font-variant-numeric: tabular-nums;
    }}
    th, td {{
      text-align: right;
      padding: 6px 6px;
      border-bottom: 1px solid var(--line);
    }}
    th:first-child, td:first-child {{ text-align: left; }}
    th {{
      font-size: 10px;
      color: var(--dim);
      letter-spacing: 0.07em;
      text-transform: uppercase;
      font-weight: 600;
    }}
    td.prn {{ color: var(--east); font-weight: 700; }}
    .sheet-foot {{
      display: flex;
      flex-wrap: wrap;
      justify-content: space-between;
      gap: 10px;
      padding: 10px 20px;
      border-top: 1px solid var(--line);
      background: #0c0c0c;
      font-size: 11px;
      color: var(--dim);
    }}
  </style>
</head>
<body>
  <div class="sheet">
    <div class="topbar">
      <div class="topbar-left">
        <span class="brand">NORDIC-GNSS</span>
        <span class="station-id">STATION // {escaped_label}</span>
      </div>
      <div class="meta">{escaped_phase} &middot; COLD START (0,0,0) &middot; {solved}/{epochs_total} EPOCHS</div>
    </div>

    <div class="sec-bar">
      <span>01 / 3D ECEF ORBITAL GEOMETRY (SCALE 1:1 &middot; 20,200 KM)</span>
      <div class="sec-controls">
        <button class="ctrl-btn" id="btn-texture">MAP: NIGHT</button>
        <button class="ctrl-btn" id="btn-rotate">SPIN: ON</button>
        <button class="ctrl-btn" id="btn-reset">RESET</button>
      </div>
    </div>

    <div class="globe-wrap">
      <div id="globe-canvas"></div>
      <div id="labels-layer"></div>
      <div class="globe-foot">DRAG: ORBIT &middot; SCROLL: ZOOM &middot; WGS84: {st_lat:.5}&deg;, {st_lon:.5}&deg;, {st_h:.1} M</div>
    </div>

    <div class="sec-bar">
      <span>02 / VALIDATION METRICS (LOCAL ENU VS GROUND TRUTH)</span>
      <span>ELEVATION MASK: 10.0&deg;</span>
    </div>

    <div class="metrics-strip">
{metrics_grid_html}
    </div>

    <div class="lower-split">
      <div class="pane">
        <div class="pane-head">
          <span>03 / ENU POSITION ERROR SERIES</span>
          <div class="legend">
            <span class="leg-e">EAST</span>
            <span class="leg-n">NORTH</span>
            <span class="leg-u">UP</span>
          </div>
        </div>
        {enu_svg}
      </div>

      <div class="pane">
        <div class="pane-head">
          <span>04 / ACTIVE GPS SATELLITES (EPOCH 1)</span>
          <span style="color:var(--dim)">N = {sat_count}</span>
        </div>
        <table>
          <thead>
            <tr><th>PRN</th><th>SUB-SAT LAT/LON</th><th>ALT</th><th>EL</th><th>AZ</th><th>CLK BIAS</th></tr>
          </thead>
          <tbody>
{sat_table_rows}
          </tbody>
        </table>
      </div>
    </div>

    <div class="sheet-foot">
      <span>ENGINE: NORDIC-GNSS v{version} (PURE RUST, ZERO EXTERNAL GNSS LIBS)</span>
      <span>ECEF: ({st_x:.2}, {st_y:.2}, {st_z:.2}) M</span>
    </div>
  </div>

  <script src="https://cdn.jsdelivr.net/npm/three@0.146.0/build/three.min.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.146.0/examples/js/controls/OrbitControls.js"></script>
  <script>
    const station = {{
      name: "{escaped_label}",
      x: {st_tx:.6}, y: {st_ty:.6}, z: {st_tz:.6}
    }};
    const satellites = [
{sat_js_items}
    ];

    const container = document.getElementById('globe-canvas');
    const labelsLayer = document.getElementById('labels-layer');

    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(40, container.clientWidth / container.clientHeight, 0.01, 150);

    const renderer = new THREE.WebGLRenderer({{ antialias: true, alpha: false }});
    renderer.setClearColor(0x060606, 1);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    renderer.setSize(container.clientWidth, container.clientHeight);
    container.appendChild(renderer.domElement);

    const controls = new THREE.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true;
    controls.dampingFactor = 0.06;
    controls.minDistance = 1.08;
    controls.maxDistance = 24.0;
    controls.autoRotate = true;
    controls.autoRotateSpeed = 0.35;

    scene.add(new THREE.AmbientLight(0xffffff, 0.95));
    const sun = new THREE.DirectionalLight(0xffffff, 0.45);
    sun.position.set(10, 8, 10);
    scene.add(sun);

    // Subtle monochrome starfield
    const starCount = 900;
    const starPos = new Float32Array(starCount * 3);
    for (let i = 0; i < starCount; i++) {{
      const r = 38 + Math.random() * 40;
      const theta = Math.random() * Math.PI * 2;
      const phi = Math.acos(2 * Math.random() - 1);
      starPos[i * 3]     = r * Math.sin(phi) * Math.cos(theta);
      starPos[i * 3 + 1] = r * Math.cos(phi);
      starPos[i * 3 + 2] = r * Math.sin(phi) * Math.sin(theta);
    }}
    const starGeo = new THREE.BufferGeometry();
    starGeo.setAttribute('position', new THREE.BufferAttribute(starPos, 3));
    scene.add(new THREE.Points(starGeo, new THREE.PointsMaterial({{ color: 0x8a8a85, size: 0.075, transparent: true, opacity: 0.65 }})));

    // 3D Earth sphere (radius = 1.0 = WGS84 semi-major axis)
    const texLoader = new THREE.TextureLoader();
    texLoader.setCrossOrigin('anonymous');
    const nightTex = texLoader.load('https://cdn.jsdelivr.net/npm/three-globe@2.31.1/example/img/earth-night.jpg');
    const dayTex = texLoader.load('https://cdn.jsdelivr.net/npm/three-globe@2.31.1/example/img/earth-blue-marble.jpg');

    const earthMat = new THREE.MeshPhongMaterial({{
      map: nightTex,
      specular: new THREE.Color(0x181818),
      shininess: 6
    }});
    scene.add(new THREE.Mesh(new THREE.SphereGeometry(1.0, 64, 64), earthMat));

    // Restrained limb edge highlight
    const limbMat = new THREE.ShaderMaterial({{
      vertexShader: `
        varying vec3 vNormal;
        void main() {{
          vNormal = normalize(normalMatrix * normal);
          gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
        }}
      `,
      fragmentShader: `
        varying vec3 vNormal;
        void main() {{
          float intensity = pow(0.62 - dot(vNormal, vec3(0.0, 0.0, 1.0)), 3.6);
          gl_FragColor = vec4(0.55, 0.72, 0.88, 1.0) * intensity * 0.55;
        }}
      `,
      blending: THREE.AdditiveBlending,
      side: THREE.BackSide,
      transparent: true
    }});
    scene.add(new THREE.Mesh(new THREE.SphereGeometry(1.05, 64, 64), limbMat));

    // Equatorial GPS orbital shell reference ring (4.17 R_E)
    const ringGeo = new THREE.RingGeometry(4.162, 4.170, 128);
    const ringMat = new THREE.MeshBasicMaterial({{ color: 0x525252, side: THREE.DoubleSide, transparent: true, opacity: 0.3 }});
    const ring = new THREE.Mesh(ringGeo, ringMat);
    ring.rotation.x = Math.PI / 2;
    scene.add(ring);

    // Distance-scaled pinpoint markers (unit sphere scaled every frame by camera distance!)
    const unitSphere = new THREE.SphereGeometry(1.0, 16, 16);
    const scaledMarkers = [];

    const stVec = new THREE.Vector3(station.x, station.y, station.z);
    const stMesh = new THREE.Mesh(unitSphere, new THREE.MeshBasicMaterial({{ color: 0x5eead4 }}));
    stMesh.position.copy(stVec);
    scene.add(stMesh);
    scaledMarkers.push({{ mesh: stMesh, factor: 0.0052, minR: 0.0012, maxR: 0.04 }});

    const trackedLabels = [];
    function addLabel(text, vec3, cssClass) {{
      const el = document.createElement('div');
      el.className = 'lbl ' + cssClass;
      el.textContent = text;
      labelsLayer.appendChild(el);
      trackedLabels.push({{ el, pos: vec3.clone() }});
    }}
    addLabel(station.name, stVec, 'lbl-station');

    const satMat = new THREE.MeshBasicMaterial({{ color: 0xff6b2b }});
    const beamMat = new THREE.LineBasicMaterial({{ color: 0xff6b2b, transparent: true, opacity: 0.36 }});

    satellites.forEach(s => {{
      const sv = new THREE.Vector3(s.x, s.y, s.z);
      const mesh = new THREE.Mesh(unitSphere, satMat);
      mesh.position.copy(sv);
      scene.add(mesh);
      scaledMarkers.push({{ mesh, factor: 0.0062, minR: 0.004, maxR: 0.07 }});

      const beamGeo = new THREE.BufferGeometry().setFromPoints([stVec, sv]);
      scene.add(new THREE.Line(beamGeo, beamMat));

      addLabel(s.prn, sv, 'lbl-sat');
    }});

    function resetCamera() {{
      const dir = stVec.clone().normalize();
      camera.position.copy(dir.multiplyScalar(9.0).add(new THREE.Vector3(2.2, 1.6, 2.2)));
      controls.target.set(0, 0, 0);
      controls.update();
    }}
    resetCamera();

    let isNight = true;
    const btnTex = document.getElementById('btn-texture');
    btnTex.addEventListener('click', () => {{
      isNight = !isNight;
      earthMat.map = isNight ? nightTex : dayTex;
      earthMat.needsUpdate = true;
      btnTex.textContent = isNight ? 'MAP: NIGHT' : 'MAP: DAY';
    }});

    const btnRot = document.getElementById('btn-rotate');
    btnRot.addEventListener('click', () => {{
      controls.autoRotate = !controls.autoRotate;
      btnRot.textContent = controls.autoRotate ? 'SPIN: ON' : 'SPIN: OFF';
    }});

    document.getElementById('btn-reset').addEventListener('click', resetCamera);

    const proj = new THREE.Vector3();
    function updateOverlays() {{
      const w = container.clientWidth;
      const h = container.clientHeight;

      // Keep markers crisp screen-space pinpoints at every zoom level
      for (const m of scaledMarkers) {{
        const dist = camera.position.distanceTo(m.mesh.position);
        const r = Math.max(m.minR, Math.min(m.maxR, dist * m.factor));
        m.mesh.scale.setScalar(r);
      }}

      for (const item of trackedLabels) {{
        proj.copy(item.pos).project(camera);
        if (proj.z > 1.0) {{
          item.el.style.display = 'none';
          continue;
        }}
        item.el.style.display = 'block';
        item.el.style.left = ((proj.x * 0.5 + 0.5) * w).toFixed(1) + 'px';
        item.el.style.top = ((-proj.y * 0.5 + 0.5) * h).toFixed(1) + 'px';
      }}
    }}

    window.addEventListener('resize', () => {{
      camera.aspect = container.clientWidth / container.clientHeight;
      camera.updateProjectionMatrix();
      renderer.setSize(container.clientWidth, container.clientHeight);
    }});

    function animate() {{
      requestAnimationFrame(animate);
      controls.update();
      updateOverlays();
      renderer.render(scene, camera);
    }}
    animate();
  </script>
</body>
</html>
"##,
        escaped_label = escaped_label,
        escaped_phase = escaped_phase,
        version = env!("CARGO_PKG_VERSION"),
        solved = records.len(),
        epochs_total = epochs_total,
        metrics_grid_html = metrics_grid_html,
        enu_svg = enu_svg,
        sat_count = first.solution.satellites.len(),
        sat_table_rows = sat_table_rows,
        st_lat = station_geo.lat_deg(),
        st_lon = station_geo.lon_deg(),
        st_h = station_geo.height_m,
        st_x = station_ecef.x,
        st_y = station_ecef.y,
        st_z = station_ecef.z,
        st_tx = st_tx,
        st_ty = st_ty,
        st_tz = st_tz,
        sat_js_items = sat_js_items,
    );

    fs::write(path, html)
}

/// Renders a crisp self-contained SVG chart of East, North, and Up error over time.
fn build_enu_svg(records: &[EpochRecord]) -> String {
    let valid: Vec<(usize, f64, f64, f64)> = records
        .iter()
        .enumerate()
        .filter_map(|(i, r)| r.enu_error.map(|e| (i, e.east_m, e.north_m, e.up_m)))
        .collect();

    if valid.len() < 2 {
        return "<p style=\"color:#7c7c78;font-size:11px\">Not enough validated epochs to plot ENU series.</p>"
            .to_string();
    }

    let step = (valid.len() / 300).max(1);
    let sampled: Vec<(usize, f64, f64, f64)> = valid.iter().step_by(step).copied().collect();

    let mut min_v = 0.0_f64;
    let mut max_v = 0.0_f64;
    for &(_, e, n, u) in &sampled {
        for v in [e, n, u] {
            if v < min_v {
                min_v = v;
            }
            if v > max_v {
                max_v = v;
            }
        }
    }
    let pad = ((max_v - min_v) * 0.12).max(2.0);
    let y_min = (min_v - pad).floor();
    let y_max = (max_v + pad).ceil();
    let y_span = (y_max - y_min).max(1.0);

    let width = 640.0;
    let height = 240.0;
    let ml = 44.0;
    let mr = 10.0;
    let mt = 10.0;
    let mb = 24.0;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let map_x = |idx: usize| -> f64 { ml + (idx as f64 / (sampled.len() - 1) as f64) * pw };
    let map_y = |v: f64| -> f64 { mt + ((y_max - v) / y_span) * ph };

    let mut pts_e = String::new();
    let mut pts_n = String::new();
    let mut pts_u = String::new();

    for (k, &(_, e, n, u)) in sampled.iter().enumerate() {
        let x = map_x(k);
        let _ = write!(pts_e, "{:.1},{:.1} ", x, map_y(e));
        let _ = write!(pts_n, "{:.1},{:.1} ", x, map_y(n));
        let _ = write!(pts_u, "{:.1},{:.1} ", x, map_y(u));
    }

    let zero_y = map_y(0.0);
    let mid_y = mt + ph * 0.5;
    let mid_val = (y_max + y_min) * 0.5;

    format!(
        r##"<svg viewBox="0 0 {width} {height}" style="width:100%;height:auto;display:block;">
  <rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="#0a0a0a" stroke="#232323" />
  <line x1="{ml}" y1="{mid_y:.1}" x2="{x_end}" y2="{mid_y:.1}" stroke="#1a1a1a" stroke-width="1" />
  <line x1="{ml}" y1="{zero_y:.1}" x2="{x_end}" y2="{zero_y:.1}" stroke="#444444" stroke-dasharray="3 3" stroke-width="1" />
  <text x="38" y="{y_top_txt}" fill="#7c7c78" font-size="10" font-family="monospace" text-anchor="end">{y_max:.0}m</text>
  <text x="38" y="{mid_y:.1}" fill="#7c7c78" font-size="10" font-family="monospace" text-anchor="end">{mid_val:.0}m</text>
  <text x="38" y="{y_bot_txt}" fill="#7c7c78" font-size="10" font-family="monospace" text-anchor="end">{y_min:.0}m</text>
  <text x="{ml}" y="{x_lbl_y}" fill="#7c7c78" font-size="10" font-family="monospace">EP 0001</text>
  <text x="{x_end}" y="{x_lbl_y}" fill="#7c7c78" font-size="10" font-family="monospace" text-anchor="end">EP {total_ep:04}</text>
  <polyline fill="none" stroke="#93c5fd" stroke-width="1.3" stroke-opacity="0.85" points="{pts_u}" />
  <polyline fill="none" stroke="#ff6b2b" stroke-width="1.5" stroke-opacity="0.95" points="{pts_e}" />
  <polyline fill="none" stroke="#5eead4" stroke-width="1.3" stroke-opacity="0.88" points="{pts_n}" />
</svg>"##,
        x_end = ml + pw,
        y_top_txt = mt + 10.0,
        y_bot_txt = mt + ph - 2.0,
        x_lbl_y = height - 6.0,
        total_ep = records.len(),
    )
}

fn html_escape(input: &str) -> String {
    input
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
