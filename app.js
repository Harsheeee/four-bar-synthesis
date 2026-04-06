// ═══════════════════════════════════════════════
//  4-Point Coupler Curve Synthesis — app.js
// ═══════════════════════════════════════════════

(() => {
"use strict";

// ── Math Utilities ──────────────────────────────
const dist = (a, b) => Math.hypot(b.x - a.x, b.y - a.y);
const cross2 = (ax, ay, bx, by) => ax * by - ay * bx;

function circleCircleInt(c1, r1, c2, r2) {
    const dx = c2.x - c1.x, dy = c2.y - c1.y;
    const d = Math.hypot(dx, dy);
    if (d > r1 + r2 + 1e-9 || d < Math.abs(r1 - r2) - 1e-9 || d < 1e-12) return null;
    const a = (r1 * r1 - r2 * r2 + d * d) / (2 * d);
    const hSq = r1 * r1 - a * a;
    const h = hSq > 0 ? Math.sqrt(hSq) : 0;
    const mx = c1.x + a * dx / d, my = c1.y + a * dy / d;
    const px = -dy / d, py = dx / d;
    return [
        { x: mx + h * px, y: my + h * py },
        { x: mx - h * px, y: my - h * py }
    ];
}

function circumcenter(a, b, c) {
    const D = 2 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
    if (Math.abs(D) < 1e-10) return null;
    const aa = a.x * a.x + a.y * a.y, bb = b.x * b.x + b.y * b.y, cc = c.x * c.x + c.y * c.y;
    return {
        x: (aa * (b.y - c.y) + bb * (c.y - a.y) + cc * (a.y - b.y)) / D,
        y: (aa * (c.x - b.x) + bb * (a.x - c.x) + cc * (b.x - a.x)) / D
    };
}

function rigidMap(srcC, srcA, point, dstC, dstA) {
    const a1 = Math.atan2(srcA.y - srcC.y, srcA.x - srcC.x);
    const a2 = Math.atan2(dstA.y - dstC.y, dstA.x - dstC.x);
    const da = a2 - a1, cos = Math.cos(da), sin = Math.sin(da);
    const dx = point.x - srcC.x, dy = point.y - srcC.y;
    return { x: dstC.x + dx * cos - dy * sin, y: dstC.y + dx * sin + dy * cos };
}

// ── Try synthesis with explicit params & intersection choices ──
// Returns linkage object or null
function trySynthesize(C1, C2, C3, C4, hrT, hcT, r, R, sideA1, sideA2, sideA4) {
    // Step 1 — HR on perp bisector of C1C3
    const mid13 = { x: (C1.x + C3.x) / 2, y: (C1.y + C3.y) / 2 };
    const d13 = { x: C3.x - C1.x, y: C3.y - C1.y };
    const len13 = Math.hypot(d13.x, d13.y);
    if (len13 < 1e-9) return null;
    const n13 = { x: -d13.y / len13, y: d13.x / len13 };
    const HR = { x: mid13.x + hrT * n13.x, y: mid13.y + hrT * n13.y };

    // Step 2 — A1, A3
    const intA1 = circleCircleInt(HR, R, C1, r);
    if (!intA1) return null;
    const intA3 = circleCircleInt(HR, R, C3, r);
    if (!intA3) return null;

    const A1 = intA1[sideA1];
    // Pick A3 so triangles C1·A1·HR and C3·A3·HR have the SAME orientation.
    // This ensures directcongruence: the rigid body motion pos1→pos3 maps HR→HR,
    // guaranteeing the coupler passes through C3.
    const orient1 = cross2(A1.x - C1.x, A1.y - C1.y, HR.x - C1.x, HR.y - C1.y);
    const orient3_0 = cross2(intA3[0].x - C3.x, intA3[0].y - C3.y, HR.x - C3.x, HR.y - C3.y);
    const A3 = (Math.sign(orient1) === Math.sign(orient3_0)) ? intA3[0] : intA3[1];

    // Step 3 — HC on perp bisector of A1A3
    const midA = { x: (A1.x + A3.x) / 2, y: (A1.y + A3.y) / 2 };
    const dA = { x: A3.x - A1.x, y: A3.y - A1.y };
    const lenA = Math.hypot(dA.x, dA.y);
    const nA = lenA > 1e-9 ? { x: -dA.y / lenA, y: dA.x / lenA } : { x: 1, y: 0 };
    const HC = { x: midA.x + hcT * nA.x, y: midA.y + hcT * nA.y };
    const crankR = dist(HC, A1);

    // Step 4 — A2, A4
    const intA2 = circleCircleInt(HC, crankR, C2, r);
    if (!intA2) return null;
    const intA4 = circleCircleInt(HC, crankR, C4, r);
    if (!intA4) return null;

    const A2 = intA2[sideA2];
    const A4 = intA4[sideA4];

    // Step 5 — B1 via inversion
    const pt2 = rigidMap(C2, A2, HR, C1, A1);
    const pt4 = rigidMap(C4, A4, HR, C1, A1);
    const B1raw = circumcenter(HR, pt2, pt4);
    if (!B1raw) return null;

    const couplerLen = dist(A1, B1raw);
    const rockerLen  = dist(HR, B1raw);

    // ── Find the correct B at each precision position ──
    // Returns the B that maps C1→Ci via the rigid body, or null if neither works.
    function findBForPos(Ai, Ci) {
        const intB = circleCircleInt(Ai, couplerLen, HR, rockerLen);
        if (!intB) return null;
        const ang1 = Math.atan2(B1raw.y - A1.y, B1raw.x - A1.x);
        for (const Bi of intB) {
            const ang = Math.atan2(Bi.y - Ai.y, Bi.x - Ai.x);
            const da = ang - ang1, c = Math.cos(da), s = Math.sin(da);
            const dx = C1.x - A1.x, dy = C1.y - A1.y;
            const Cc = { x: Ai.x + dx * c - dy * s, y: Ai.y + dx * s + dy * c };
            if (dist(Cc, Ci) < 0.02 * dist(C1, C3)) return Bi;
        }
        return null;
    }

    const bAtC1 = findBForPos(A1, C1); if (!bAtC1) return null;
    const bAtC2 = findBForPos(A2, C2); if (!bAtC2) return null;
    const bAtC3 = findBForPos(A3, C3); if (!bAtC3) return null;
    const bAtC4 = findBForPos(A4, C4); if (!bAtC4) return null;

    return { HR, HC, A1, A2, A3, A4,
             B1: bAtC1, B2: bAtC2, B3: bAtC3, B4: bAtC4,
             C1, C2, C3, C4, pt2, pt4, crankR,
             mid13, n13, midA, nA, R, r, couplerLen, rockerLen };
}

// ── State ───────────────────────────────────────
const state = {
    points: [],
    view: { cx: 0, cy: 0, zoom: 40 },
    linkage: null,
    couplerCurve: [],
    animating: false,
    animAngle: 0,
    showConstruction: true,
    showLabels: true,
    dragging: null,
    // remember which intersection sides work
    bestSides: [0, 0, 0],
};

// ── DOM refs ────────────────────────────────────
const canvas = document.getElementById('canvas');
const ctx = canvas.getContext('2d');
const statusMsg = document.getElementById('status-msg');
const pointList = document.getElementById('point-list');
const slidersSection = document.getElementById('sliders-section');
const togglesSection = document.getElementById('toggles-section');
const errorSection = document.getElementById('error-section');
const errorMsg = document.getElementById('error-msg');

const sliders = {
    hr: document.getElementById('slider-hr'),
    R:  document.getElementById('slider-R'),
    r:  document.getElementById('slider-r'),
    hc: document.getElementById('slider-hc'),
};
const vals = {
    hr: document.getElementById('val-hr'),
    R:  document.getElementById('val-R'),
    r:  document.getElementById('val-r'),
    hc: document.getElementById('val-hc'),
};

// ── Coordinate transforms ───────────────────────
function worldToScreen(p) {
    const { cx, cy, zoom } = state.view;
    return {
        x: (p.x - cx) * zoom + canvas.width / 2,
        y: -(p.y - cy) * zoom + canvas.height / 2
    };
}
function screenToWorld(sx, sy) {
    const { cx, cy, zoom } = state.view;
    return {
        x: (sx - canvas.width / 2) / zoom + cx,
        y: -(sy - canvas.height / 2) / zoom + cy
    };
}

// ── Zoom to fit all linkage points ──────────────
function zoomToFit() {
    const pts = [...state.points];
    const L = state.linkage;
    if (L) {
        pts.push(L.HR, L.HC, L.A1, L.A2, L.A3, L.A4, L.B1);
        // include coupler curve extents
        for (const f of state.couplerCurve) {
            if (f) pts.push(f.C);
        }
    }
    if (pts.length === 0) return;
    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (const p of pts) {
        if (p.x < minX) minX = p.x;
        if (p.y < minY) minY = p.y;
        if (p.x > maxX) maxX = p.x;
        if (p.y > maxY) maxY = p.y;
    }
    const pad = 0.15; // 15% padding on each side
    const rangeX = (maxX - minX) || 1;
    const rangeY = (maxY - minY) || 1;
    const cx = (minX + maxX) / 2;
    const cy = (minY + maxY) / 2;
    const canvasW = canvas.clientWidth;
    const canvasH = canvas.clientHeight;
    const zoomX = canvasW / (rangeX * (1 + 2 * pad));
    const zoomY = canvasH / (rangeY * (1 + 2 * pad));
    state.view.zoom = Math.max(2, Math.min(400, Math.min(zoomX, zoomY)));
    state.view.cx = cx;
    state.view.cy = cy;
}

// ── Synthesis (reads from sliders) ──────────────
function synthesize() {
    if (state.points.length < 4) { state.linkage = null; return; }
    const [C1, C2, C3, C4] = state.points;
    const hrT = +sliders.hr.value, R = +sliders.R.value, r = +sliders.r.value, hcT = +sliders.hc.value;

    // try all 8 intersection side combos, prefer the last known good one first
    const combos = [];
    combos.push([...state.bestSides]);
    for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let c = 0; c < 2; c++) {
        if (a === state.bestSides[0] && b === state.bestSides[1] && c === state.bestSides[2]) continue;
        combos.push([a, b, c]);
    }

    for (const [sa, sb, sc] of combos) {
        const L = trySynthesize(C1, C2, C3, C4, hrT, hcT, r, R, sa, sb, sc);
        if (L) {
            state.bestSides = [sa, sb, sc];
            hideErr();
            state.linkage = L;
            computeCouplerCurve();
            zoomToFit();
            return;
        }
    }
    // nothing worked
    showErr("No valid linkage for current parameters — adjust the sliders.");
}

// ── Coupler curve: anchor-guided tracking ────────
// At each of the 4 precision positions we know the EXACT (A, B, C).
// We sort those anchors by crank angle, then sweep between them using
// nearest-neighbor on C starting from the known-correct B — so the
// correct branch is guaranteed at every anchor and can never be lost.
function computeCouplerCurve() {
    const L = state.linkage;
    if (!L) { state.couplerCurve = []; return; }
    const { HC, HR, A1, A2, A3, A4,
             B1, B2, B3, B4,
             C1, C2, C3, C4,
             couplerLen, rockerLen, crankR } = L;

    // Rigid-body helper: given (A, B), compute the coupler point C
    const refAng = Math.atan2(B1.y - A1.y, B1.x - A1.x);
    const dxC = C1.x - A1.x, dyC = C1.y - A1.y;
    function bToC(A, B) {
        const da = Math.atan2(B.y - A.y, B.x - A.x) - refAng;
        const c = Math.cos(da), s = Math.sin(da);
        return { x: A.x + dxC * c - dyC * s, y: A.y + dxC * s + dyC * c };
    }

    // Build the 4 anchor positions sorted by crank angle from A1
    const th1 = Math.atan2(A1.y - HC.y, A1.x - HC.x);
    function crankAngle(A) {
        let a = Math.atan2(A.y - HC.y, A.x - HC.x) - th1;
        if (a < 0) a += 2 * Math.PI;
        return a;
    }
    const anchors = [
        { A: A1, B: B1, C: C1, th: 0 },
        { A: A2, B: B2, C: C2, th: crankAngle(A2) },
        { A: A3, B: B3, C: C3, th: crankAngle(A3) },
        { A: A4, B: B4, C: C4, th: crankAngle(A4) },
    ].sort((a, b) => a.th - b.th);
    // wrap: add first anchor again at th + 2π to close the loop
    anchors.push({ ...anchors[0], th: 2 * Math.PI });

    const N = 1440;
    const curve = [];

    // Sweep each segment between consecutive anchors
    for (let seg = 0; seg < anchors.length - 1; seg++) {
        const aStart = anchors[seg];
        const aEnd   = anchors[seg + 1];
        const iStart = Math.round(aStart.th / (2 * Math.PI) * N);
        const iEnd   = Math.round(aEnd.th   / (2 * Math.PI) * N);

        let prevC = aStart.C;
        let prevB = aStart.B;

        for (let i = iStart; i <= iEnd; i++) {
            const th = th1 + (2 * Math.PI * i) / N;
            const A = { x: HC.x + crankR * Math.cos(th), y: HC.y + crankR * Math.sin(th) };
            const intB = circleCircleInt(A, couplerLen, HR, rockerLen);
            if (!intB) { curve.push(null); prevC = null; continue; }

            // Prefer nearest C to prevC
            const C0 = bToC(A, intB[0]);
            const C1c = bToC(A, intB[1]);
            const useFirst = prevC ? dist(C0, prevC) <= dist(C1c, prevC) : true;
            const B = useFirst ? intB[0] : intB[1];
            const C = useFirst ? C0 : C1c;

            // Break path on large jumps
            if (prevC && dist(C, prevC) > crankR * 0.4) {
                curve.push(null);
            }
            // Avoid duplicate entries at segment boundaries
            if (seg > 0 && i === iStart) { prevC = C; prevB = B; continue; }
            curve.push({ A, B, C, th });
            prevC = C;
            prevB = B;
        }
    }
    state.couplerCurve = curve;
}

// ── Error display ───────────────────────────────
function showErr(msg) {
    state.linkage = null; state.couplerCurve = [];
    errorMsg.textContent = msg;
    errorSection.style.display = '';
}
function hideErr() { errorSection.style.display = 'none'; }

// ── Grashof check (strict) ───────────────────────
// Returns true if the shortest link can make a full revolution w.r.t. adjacent links.
// For crank-rocker: crank is shortest, ground+crank < coupler+rocker.
function isGrashof(crankR, couplerLen, rockerLen, groundLen) {
    const links = [crankR, couplerLen, rockerLen, groundLen].sort((a, b) => a - b);
    return (links[0] + links[3]) < (links[1] + links[2]) - 1e-9;
}

// ── Check continuity of the coupler path ─────────
// Returns { ok, gapCount } where gapCount is number of dead-zone samples.
function checkContinuity(L) {
    const { HC, HR, couplerLen, rockerLen, crankR } = L;
    const groundLen = dist(HC, HR);

    // Grashof mandatory
    if (!isGrashof(crankR, couplerLen, rockerLen, groundLen)) return { ok: false, gapCount: Infinity };

    // Sample all 360° (120 points) — any dead zone fails immediately
    const N = 120;
    let gapCount = 0;
    for (let i = 0; i < N; i++) {
        const th = -Math.PI + (2 * Math.PI * i) / N;
        const Ax = HC.x + crankR * Math.cos(th), Ay = HC.y + crankR * Math.sin(th);
        const dAHR = Math.hypot(Ax - HR.x, Ay - HR.y);
        if (dAHR > couplerLen + rockerLen - 1e-9 || dAHR < Math.abs(couplerLen - rockerLen) + 1e-9) {
            gapCount++;
        }
    }
    return { ok: gapCount === 0, gapCount };
}

// ── Search for valid initial parameters (async) ─────────
// Calls callback(config) when done, where config may be null.
function findValidConfig(callback) {
    const [C1, C2, C3, C4] = state.points;
    const scale = dist(C1, C3) || 1;

    // Build search grids — explore a wide range of free choices
    const HRs = [], Rs = [], rs = [], HCs = [];
    for (let i = -10; i <= 10; i++) HRs.push(i * scale * 0.3);
    for (let i = 1;  i <= 20; i++) Rs.push(i * scale * 0.18);
    for (let i = 1;  i <= 20; i++) rs.push(i * scale * 0.18);
    for (let i = -10; i <= 10; i++) HCs.push(i * scale * 0.3);
    const sideChoices = [[0,0,0],[0,0,1],[0,1,0],[0,1,1],[1,0,0],[1,0,1],[1,1,0],[1,1,1]];

    let bestConfig = null;
    let bestScore = -Infinity;

    // Iterate in chunks via setTimeout so UI stays responsive
    let hi = 0;
    function step() {
        const tStart = performance.now();
        while (hi < HRs.length) {
            const hrT = HRs[hi++];
            for (const R of Rs) {
                for (const r of rs) {
                    for (const hcT of HCs) {
                        for (const [sa, sb, sc] of sideChoices) {
                            const L = trySynthesize(C1, C2, C3, C4, hrT, hcT, r, R, sa, sb, sc);
                            if (!L) continue;

                            const { ok, gapCount } = checkContinuity(L);
                            if (!ok) continue; // Grashof + zero dead-zone mandatory

                            // Score: prefer well-balanced links (small max/min ratio)
                            const links = [L.crankR, L.couplerLen, L.rockerLen, dist(L.HC, L.HR)];
                            const maxL = Math.max(...links), minL = Math.min(...links);
                            const score = -(maxL / (minL + 1e-9));
                            if (score > bestScore) {
                                bestScore = score;
                                bestConfig = { hrT, hcT, r: L.r, R: L.R, sides: [sa, sb, sc] };
                            }
                        }
                    }
                }
            }
            // Yield every ~50ms to keep UI alive and show progress
            if (performance.now() - tStart > 50) {
                const pct = Math.round((hi / HRs.length) * 100);
                statusMsg.innerHTML = `<span class="dot pulse"></span> Searching… <strong>${pct}%</strong>`;
                setTimeout(step, 0);
                return;
            }
        }
        // Done
        callback(bestConfig);
    }
    setTimeout(step, 0);
}

function setDefaults() {
    const [C1,, C3] = state.points;
    const d = dist(C1, C3) || 1;

    // set slider ranges
    sliders.hr.min = -4 * d; sliders.hr.max = 4 * d; sliders.hr.step = d * 0.005;
    sliders.R.min = 0.05;    sliders.R.max = 6 * d;  sliders.R.step = d * 0.005;
    sliders.r.min = 0.05;    sliders.r.max = 6 * d;  sliders.r.step = d * 0.005;
    sliders.hc.min = -4 * d; sliders.hc.max = 4 * d; sliders.hc.step = d * 0.005;

    statusMsg.innerHTML = `<span class="dot pulse"></span> Searching for valid Grashof configuration…`;

    findValidConfig(config => {
        if (config) {
            sliders.hr.value = config.hrT;
            sliders.R.value  = config.R;
            sliders.r.value  = config.r;
            sliders.hc.value = config.hcT;
            state.bestSides  = config.sides;
            hideErr();
            statusMsg.innerHTML = `<span class="dot done"></span> Grashof config found! Adjust sliders to explore.`;
            updateValDisplays();
            synthesize();
        } else {
            const scale = d * 0.6;
            sliders.hr.value = scale * 0.8;
            sliders.R.value  = scale * 1.1;
            sliders.r.value  = scale * 0.75;
            sliders.hc.value = -scale * 0.3;
            updateValDisplays();
            showErr("No Grashof configuration found for these 4 points — the points may be geometrically incompatible. Try adjusting them or tune the sliders manually.");
        }
    });
}


function updateValDisplays() {
    vals.hr.textContent = (+sliders.hr.value).toFixed(2);
    vals.R.textContent  = (+sliders.R.value).toFixed(2);
    vals.r.textContent  = (+sliders.r.value).toFixed(2);
    vals.hc.textContent = (+sliders.hc.value).toFixed(2);
}

// ── Drawing ─────────────────────────────────────
function resize() {
    const dpr = window.devicePixelRatio || 1;
    const w = canvas.parentElement.clientWidth, h = canvas.parentElement.clientHeight;
    canvas.width = w * dpr; canvas.height = h * dpr;
    canvas.style.width = w + 'px'; canvas.style.height = h + 'px';
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
}

function drawGrid() {
    const w = canvas.clientWidth, h = canvas.clientHeight;
    const { zoom } = state.view;
    let spacing = 1;
    const minPx = 30;
    while (spacing * zoom < minPx) spacing *= 2;
    while (spacing * zoom > minPx * 4) spacing /= 2;

    const tl = screenToWorld(0, h), br = screenToWorld(w, 0);
    const startX = Math.floor(tl.x / spacing) * spacing;
    const startY = Math.floor(tl.y / spacing) * spacing;

    ctx.strokeStyle = 'rgba(0,0,0,0.05)';
    ctx.lineWidth = 0.5;
    for (let x = startX; x <= br.x; x += spacing) {
        const sx = worldToScreen({ x, y: 0 }).x;
        ctx.beginPath(); ctx.moveTo(sx, 0); ctx.lineTo(sx, h); ctx.stroke();
    }
    for (let y = startY; y <= br.y; y += spacing) {
        const sy = worldToScreen({ x: 0, y }).y;
        ctx.beginPath(); ctx.moveTo(0, sy); ctx.lineTo(w, sy); ctx.stroke();
    }

    ctx.strokeStyle = 'rgba(0,0,0,0.15)'; ctx.lineWidth = 1;
    const ox = worldToScreen({ x: 0, y: 0 });
    ctx.beginPath(); ctx.moveTo(0, ox.y); ctx.lineTo(w, ox.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(ox.x, 0); ctx.lineTo(ox.x, h); ctx.stroke();
}

function drawDot(p, radius, color, label) {
    const s = worldToScreen(p);
    ctx.beginPath(); ctx.arc(s.x, s.y, radius, 0, Math.PI * 2);
    ctx.fillStyle = color; ctx.fill();
    ctx.beginPath(); ctx.arc(s.x, s.y, radius + 3, 0, Math.PI * 2);
    ctx.fillStyle = color.replace(')', ',0.15)').replace('rgb', 'rgba'); ctx.fill();
    if (label && state.showLabels) {
        ctx.font = '600 11px Inter, sans-serif';
        ctx.fillStyle = color;
        ctx.fillText(label, s.x + radius + 5, s.y - radius - 2);
    }
}

function drawLine(a, b, color, width, dash) {
    const sa = worldToScreen(a), sb = worldToScreen(b);
    ctx.beginPath(); ctx.setLineDash(dash || []);
    ctx.strokeStyle = color; ctx.lineWidth = width;
    ctx.moveTo(sa.x, sa.y); ctx.lineTo(sb.x, sb.y); ctx.stroke();
    ctx.setLineDash([]);
}

function drawCircle(center, radius, color, width, dash) {
    const sc = worldToScreen(center);
    const sr = radius * state.view.zoom;
    ctx.beginPath(); ctx.setLineDash(dash || []);
    ctx.strokeStyle = color; ctx.lineWidth = width;
    ctx.arc(sc.x, sc.y, sr, 0, Math.PI * 2); ctx.stroke();
    ctx.setLineDash([]);
}

function drawTriangle(a, b, c, fillColor, strokeColor) {
    const sa = worldToScreen(a), sb = worldToScreen(b), sc2 = worldToScreen(c);
    ctx.beginPath(); ctx.moveTo(sa.x, sa.y); ctx.lineTo(sb.x, sb.y); ctx.lineTo(sc2.x, sc2.y); ctx.closePath();
    if (fillColor) { ctx.fillStyle = fillColor; ctx.fill(); }
    if (strokeColor) { ctx.strokeStyle = strokeColor; ctx.lineWidth = 2; ctx.stroke(); }
}

function drawGroundHatch(p) {
    const s = worldToScreen(p);
    const sz = 8;
    ctx.beginPath();
    ctx.moveTo(s.x - sz, s.y); ctx.lineTo(s.x, s.y - sz); ctx.lineTo(s.x + sz, s.y);
    ctx.lineTo(s.x - sz, s.y);
    ctx.strokeStyle = 'rgba(0,0,0,0.4)'; ctx.lineWidth = 1.5; ctx.stroke();
    ctx.beginPath();
    for (let i = -3; i <= 3; i++) {
        const ox = i * 4;
        ctx.moveTo(s.x + ox - 2, s.y + 2); ctx.lineTo(s.x + ox + 2, s.y + 6);
    }
    ctx.strokeStyle = 'rgba(0,0,0,0.2)'; ctx.lineWidth = 1; ctx.stroke();
}

function drawScene() {
    const w = canvas.clientWidth, h = canvas.clientHeight;
    ctx.clearRect(0, 0, w, h);
    drawGrid();

    const ptColors = ['#0284c7', '#059669', '#db2777', '#d97706'];
    const ptLabels = ['C₁', 'C₂', 'C₃', 'C₄'];
    state.points.forEach((p, i) => drawDot(p, 6, ptColors[i], ptLabels[i]));

    const L = state.linkage;
    if (!L) return;

    // ── construction ──
    if (state.showConstruction) {
        const extLen = 500 / state.view.zoom;
        drawLine(
            { x: L.mid13.x + extLen * L.n13.x, y: L.mid13.y + extLen * L.n13.y },
            { x: L.mid13.x - extLen * L.n13.x, y: L.mid13.y - extLen * L.n13.y },
            'rgba(0,0,0,0.15)', 1, [6, 6]
        );
        drawLine(
            { x: L.midA.x + extLen * L.nA.x, y: L.midA.y + extLen * L.nA.y },
            { x: L.midA.x - extLen * L.nA.x, y: L.midA.y - extLen * L.nA.y },
            'rgba(0,0,0,0.15)', 1, [6, 6]
        );
        drawCircle(L.HR, L.R, 'rgba(5,150,105,0.2)', 1, [4, 4]);
        drawCircle(L.C1, L.r, 'rgba(2,132,199,0.15)', 1, [3, 3]);
        drawCircle(L.C3, L.r, 'rgba(219,39,119,0.15)', 1, [3, 3]);
        drawCircle(L.HC, L.crankR, 'rgba(37,99,235,0.2)', 1, [4, 4]);
        drawCircle(L.C2, L.r, 'rgba(5,150,105,0.15)', 1, [3, 3]);
        drawCircle(L.C4, L.r, 'rgba(217,119,6,0.15)', 1, [3, 3]);

        drawDot(L.A1, 4, 'rgba(37,99,235,0.8)', 'A₁');
        drawDot(L.A2, 4, 'rgba(37,99,235,0.5)', 'A₂');
        drawDot(L.A3, 4, 'rgba(37,99,235,0.5)', 'A₃');
        drawDot(L.A4, 4, 'rgba(37,99,235,0.5)', 'A₄');
        drawDot(L.pt2, 3, 'rgba(0,0,0,0.3)', '2\'');
        drawDot(L.pt4, 3, 'rgba(0,0,0,0.3)', '4\'');
    }

    // ── coupler curve ──
    if (state.couplerCurve.length > 0) {
        ctx.beginPath();
        let started = false;
        state.couplerCurve.forEach(f => {
            if (!f) { started = false; return; }
            const s = worldToScreen(f.C);
            if (!started) { ctx.moveTo(s.x, s.y); started = true; }
            else ctx.lineTo(s.x, s.y);
        });
        ctx.strokeStyle = 'rgba(147,51,234,0.7)';
        ctx.lineWidth = 2; ctx.stroke();
    }

    // ── linkage at current position ──
    const drawLinkage = (A, B, C, showTriLabel) => {
        drawLine(L.HC, L.HR, 'rgba(0,0,0,0.3)', 2, [8, 6]);
        drawGroundHatch(L.HC); drawGroundHatch(L.HR);
        drawLine(L.HC, A, '#2563eb', 3);
        drawTriangle(A, B, C, 'rgba(234,88,12,0.15)', 'rgba(234,88,12,0.8)');
        drawLine(L.HR, B, '#059669', 3);
        drawDot(L.HC, 7, '#d97706', 'H_C');
        drawDot(L.HR, 7, '#d97706', 'H_R');
        drawDot(A, 5, '#2563eb', showTriLabel ? 'A' : 'A₁');
        drawDot(B, 5, '#059669', showTriLabel ? 'B' : 'B₁');
        if (showTriLabel) drawDot(C, 6, '#ea580c', 'C');
    };

    if (!state.animating) {
        drawLinkage(L.A1, L.B1, L.C1, false);
    } else {
        const idx = Math.floor((state.animAngle / (2 * Math.PI)) * state.couplerCurve.length) % state.couplerCurve.length;
        const frame = state.couplerCurve[idx >= 0 ? idx : 0];
        if (frame) drawLinkage(frame.A, frame.B, frame.C, true);
    }

    // re-draw precision points on top
    state.points.forEach((p, i) => drawDot(p, 6, ptColors[i], ptLabels[i]));
}

// ── Animation loop ──────────────────────────────
let lastTime = 0;
function animLoop(ts) {
    if (state.animating && state.linkage) {
        const dt = (ts - lastTime) / 1000;
        state.animAngle = (state.animAngle + dt * 1.2) % (2 * Math.PI);
    }
    lastTime = ts;
    drawScene();
    requestAnimationFrame(animLoop);
}

// ── Status / UI helpers ─────────────────────────
const sub = n => '₁₂₃₄'[n];
function updateStatus() {
    const n = state.points.length;
    if (n < 4) {
        statusMsg.innerHTML = `<span class="dot pulse"></span> Click on the canvas to place <strong>Point C${sub(n)}</strong>`;
    } else {
        slidersSection.style.display = '';
        togglesSection.style.display = '';
    }
    pointList.innerHTML = state.points.map((p, i) =>
        `<div class="point-entry"><strong>C${sub(i)}</strong> (${p.x.toFixed(2)}, ${p.y.toFixed(2)})</div>`
    ).join('');
}

// ── Events ──────────────────────────────────────
canvas.addEventListener('mousedown', e => {
    if (e.button === 1 || (e.button === 0 && e.shiftKey)) {
        state.dragging = { type: 'pan', startX: e.clientX, startY: e.clientY, origCx: state.view.cx, origCy: state.view.cy };
        canvas.style.cursor = 'grabbing';
        return;
    }
    if (e.button === 0 && state.points.length < 4) {
        const rect = canvas.getBoundingClientRect();
        const wp = screenToWorld(e.clientX - rect.left, e.clientY - rect.top);
        state.points.push(wp);
        updateStatus();
        if (state.points.length === 4) {
            setDefaults(); // async — calls synthesize() when done
        }
    }
});

canvas.addEventListener('mousemove', e => {
    if (!state.dragging) return;
    if (state.dragging.type === 'pan') {
        const dx = (e.clientX - state.dragging.startX) / state.view.zoom;
        const dy = -(e.clientY - state.dragging.startY) / state.view.zoom;
        state.view.cx = state.dragging.origCx - dx;
        state.view.cy = state.dragging.origCy - dy;
    }
});

window.addEventListener('mouseup', () => { state.dragging = null; canvas.style.cursor = 'crosshair'; });

canvas.addEventListener('wheel', e => {
    e.preventDefault();
    const factor = e.deltaY < 0 ? 1.12 : 1 / 1.12;
    const rect = canvas.getBoundingClientRect();
    const mx = e.clientX - rect.left, my = e.clientY - rect.top;
    const wp = screenToWorld(mx, my);
    state.view.zoom *= factor;
    state.view.zoom = Math.max(2, Math.min(400, state.view.zoom));
    state.view.cx = wp.x - (mx - canvas.clientWidth / 2) / state.view.zoom;
    state.view.cy = wp.y + (my - canvas.clientHeight / 2) / state.view.zoom;
}, { passive: false });

Object.keys(sliders).forEach(k => {
    sliders[k].addEventListener('input', () => { updateValDisplays(); synthesize(); });
});

document.getElementById('toggle-construction').addEventListener('change', e => { state.showConstruction = e.target.checked; });
document.getElementById('toggle-labels').addEventListener('change', e => { state.showLabels = e.target.checked; });
document.getElementById('toggle-animate').addEventListener('change', e => { state.animating = e.target.checked; state.animAngle = 0; });

document.getElementById('btn-reset').addEventListener('click', () => {
    state.points = []; state.linkage = null; state.couplerCurve = [];
    state.animating = false; state.animAngle = 0;
    document.getElementById('toggle-animate').checked = false;
    slidersSection.style.display = 'none'; togglesSection.style.display = 'none';
    hideErr(); updateStatus();
});

// ── Init ────────────────────────────────────────
window.addEventListener('resize', resize);
resize();
updateStatus();
requestAnimationFrame(animLoop);

})();
