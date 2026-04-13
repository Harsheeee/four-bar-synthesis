// --- 2D Geometry Helper Functions ---
function dist(p1, p2) { return Math.sqrt((p2.x - p1.x) ** 2 + (p2.y - p1.y) ** 2); }
function midpoint(p1, p2) { return { x: (p1.x + p2.x) / 2, y: (p1.y + p2.y) / 2 }; }
function midNormalPoint(p1, p2, t) {
    let mid = midpoint(p1, p2);
    let dx = p2.x - p1.x, dy = p2.y - p1.y;
    return { x: mid.x - dy * t, y: mid.y + dx * t };
}
function circleIntersections(c1, r1, c2, r2) {
    let d = dist(c1, c2);
    if (d > r1 + r2 || d < Math.abs(r1 - r2) || d === 0) return null;
    let a = (r1 ** 2 - r2 ** 2 + d ** 2) / (2 * d);
    let h = Math.sqrt(r1 ** 2 - a ** 2);
    let p2 = { x: c1.x + a * (c2.x - c1.x) / d, y: c1.y + a * (c2.y - c1.y) / d };
    let rx = -h * (c2.y - c1.y) / d, ry = h * (c2.x - c1.x) / d;
    return [{ x: p2.x + rx, y: p2.y + ry }, { x: p2.x - rx, y: p2.y - ry }];
}
function angle(p1, p2) { return Math.atan2(p2.y - p1.y, p2.x - p1.x); }
function rotatePoint(p, center, angleRad) {
    let cos = Math.cos(angleRad), sin = Math.sin(angleRad);
    let dx = p.x - center.x, dy = p.y - center.y;
    return { x: center.x + dx * cos - dy * sin, y: center.y + dx * sin + dy * cos };
}
function kinematicInversion(C1, A1, Ci, Ai, HR) {
    let deltaTheta = angle(C1, A1) - angle(Ci, Ai);
    let HR_rotated = rotatePoint({ x: HR.x - Ci.x, y: HR.y - Ci.y }, { x: 0, y: 0 }, deltaTheta);
    return { x: HR_rotated.x + C1.x, y: HR_rotated.y + C1.y };
}
function circumcenter(p1, p2, p3) {
    let D = 2 * (p1.x * (p2.y - p3.y) + p2.x * (p3.y - p1.y) + p3.x * (p1.y - p2.y));
    if (Math.abs(D) < 0.0001) return null;
    let Ux = ((p1.x ** 2 + p1.y ** 2) * (p2.y - p3.y) + (p2.x ** 2 + p2.y ** 2) * (p3.y - p1.y) + (p3.x ** 2 + p3.y ** 2) * (p1.y - p2.y)) / D;
    let Uy = ((p1.x ** 2 + p1.y ** 2) * (p3.x - p2.x) + (p2.x ** 2 + p2.y ** 2) * (p1.x - p3.x) + (p3.x ** 2 + p3.y ** 2) * (p2.x - p1.x)) / D;
    return { x: Ux, y: Uy };
}

// --- Complex Math for Burmester ---
const C = (r, i = 0) => ({ r, i });
const Cadd = (a, b) => ({ r: a.r + b.r, i: a.i + b.i });
const Csub = (a, b) => ({ r: a.r - b.r, i: a.i - b.i });
const Cmul = (a, b) => ({ r: a.r * b.r - a.i * b.i, i: a.r * b.i + a.i * b.r });
const Cdiv = (a, b) => {
    const den = b.r * b.r + b.i * b.i;
    return { r: (a.r * b.r + a.i * b.i) / den, i: (a.i * b.r - a.r * b.i) / den };
};
const Cexp = (th) => ({ r: Math.cos(th), i: Math.sin(th) });
const Cconj = (a) => ({ r: a.r, i: -a.i });
const CabsSq = (a) => a.r * a.r + a.i * a.i;

function synthesizeDyad(R, phi, gam2) {
    const delta = R.map(pt => Csub(pt, R[0]));

    // Burmester Delta vectors (MATLAB: Delta(1) through Delta(4))
    const ePhi2 = Csub(Cexp(phi[1]), C(1)), 
          ePhi3 = Csub(Cexp(phi[2]), C(1)), 
          ePhi4 = Csub(Cexp(phi[3]), C(1)), 
          eGam2 = Csub(Cexp(gam2), C(1));

    const D2 = Csub(Cmul(delta[2], ePhi4), Cmul(delta[3], ePhi3));
    const D3 = Csub(Cmul(delta[3], ePhi2), Cmul(delta[1], ePhi4));
    const D4 = Csub(Cmul(delta[1], ePhi3), Cmul(delta[2], ePhi2));
    const D1 = Csub(Csub(Cmul(eGam2, D2), D3), D4);

    const A = Cmul(Cconj(D1), D3).r;
    const B = Cmul(Cconj(D1), D3).i;
    const C_val = CabsSq(D1) + CabsSq(D3) - CabsSq(D4);
    const disc = 4 * A * A + 4 * B * B - C_val * C_val;

    if (disc < 0) return null; // No real solution for gam3
    
    // Choose the first root for gam3
    const gam3 = 2 * Math.atan((2 * B - Math.sqrt(disc)) / (C_val - 2 * A));

    // Solve Linear System: AA * [Z3, Z2]^T = CC
    const a11 = ePhi2, a12 = eGam2;
    const a21 = ePhi3, a22 = Csub(Cexp(gam3), C(1));
    const det = Csub(Cmul(a11, a22), Cmul(a12, a21));

    if (CabsSq(det) < 1e-8) return null;

    // Cramer's Rule for Z3 and Z2
    const Z3 = Cdiv(Csub(Cmul(delta[1], a22), Cmul(a12, delta[2])), det); 
    const Z2 = Cdiv(Csub(Cmul(a11, delta[2]), Cmul(delta[1], a21)), det); 

    return { 
        ground: Csub(Csub(R[0], Z2), Z3), // Z0 = R1 - Z2 - Z3
        crankVec: Z2, 
        couplerVec: Z3 
    };
}

// --- State Variables ---
let isPlaying = true;
let crankAngle = 0;
let rotationDir = 1;
let tracePoints = [];
let fullTrajectory = [];
let sys = null;
let lastB = null;
let isSolving = false;

const canvas = document.getElementById('canvas');
const ctx = canvas.getContext('2d');
const errorMsg = document.getElementById('error-msg');
const searchStatus = document.getElementById('search-status');
const log = document.getElementById('log');

function resizeCanvas() {
    canvas.width = canvas.parentElement.clientWidth;
    canvas.height = canvas.parentElement.clientHeight;
}
window.addEventListener('resize', () => { resizeCanvas(); performSynthesis(); });
resizeCanvas();

let Pts = {
    C1: { x: 400, y: 500 }, C2: { x: 550, y: 350 },
    C3: { x: 700, y: 300 }, C4: { x: 850, y: 450 }
};

let draggedPoint = null;
let offsetX = 0;
let offsetY = 0;
let scale = 1;
let isPanning = false;
let startPanX = 0;
let startPanY = 0;

canvas.addEventListener('wheel', (e) => {
    e.preventDefault();
    const rect = canvas.getBoundingClientRect();
    const mouseX = e.clientX - rect.left;
    const mouseY = e.clientY - rect.top;
    const worldX = (mouseX - offsetX) / scale;
    const worldY = (mouseY - offsetY) / scale;
    const zoomFactor = 1.1;
    if (e.deltaY < 0) scale *= zoomFactor;
    else scale /= zoomFactor;
    scale = Math.max(0.1, Math.min(scale, 10.0));
    offsetX = mouseX - worldX * scale;
    offsetY = mouseY - worldY * scale;
});

canvas.addEventListener('mousedown', (e) => {
    const rect = canvas.getBoundingClientRect();
    const mouseX = e.clientX - rect.left;
    const mouseY = e.clientY - rect.top;
    const worldX = (mouseX - offsetX) / scale;
    const worldY = (mouseY - offsetY) / scale;
    const hitDistance = 20 / scale;
    for (let key in Pts) {
        if (dist({ x: worldX, y: worldY }, Pts[key]) < hitDistance) {
            draggedPoint = Pts[key];
            canvas.style.cursor = 'grabbing';
            return;
        }
    }
    isPanning = true;
    startPanX = mouseX - offsetX;
    startPanY = mouseY - offsetY;
    canvas.style.cursor = 'move';
});

canvas.addEventListener('mousemove', (e) => {
    const rect = canvas.getBoundingClientRect();
    const mouseX = e.clientX - rect.left;
    const mouseY = e.clientY - rect.top;
    if (draggedPoint) {
        draggedPoint.x = (mouseX - offsetX) / scale;
        draggedPoint.y = (mouseY - offsetY) / scale;
        if(!isSolving) performSynthesis();
    } else if (isPanning) {
        offsetX = mouseX - startPanX;
        offsetY = mouseY - startPanY;
    } else {
        const worldX = (mouseX - offsetX) / scale;
        const worldY = (mouseY - offsetY) / scale;
        const hitDistance = 20 / scale;
        let hovering = Object.values(Pts).some(p => dist({ x: worldX, y: worldY }, p) < hitDistance);
        canvas.style.cursor = hovering ? 'grab' : 'default';
    }
});

canvas.addEventListener('mouseup', () => { draggedPoint = null; isPanning = false; canvas.style.cursor = 'default'; });
canvas.addEventListener('mouseleave', () => { draggedPoint = null; isPanning = false; canvas.style.cursor = 'default'; });

// --- Pure Synthesis Math Function ---
function evaluateGraphical(constR, const_r, t_HR, t_HC) {
    let HR = midNormalPoint(Pts.C1, Pts.C3, t_HR);
    let A1_opts = circleIntersections(HR, constR, Pts.C1, const_r);
    let A3_opts = circleIntersections(HR, constR, Pts.C3, const_r);
    if (!A1_opts || !A3_opts) return null;
    let A1 = A1_opts[0], A3 = A3_opts[0];
    let HC = midNormalPoint(A1, A3, t_HC);
    let crankLen = dist(HC, A1);
    let A2_opts = circleIntersections(HC, crankLen, Pts.C2, const_r);
    let A4_opts = circleIntersections(HC, crankLen, Pts.C4, const_r);
    if (!A2_opts || !A4_opts) return null;
    let A2 = A2_opts[0], A4 = A4_opts[0];
    let point2 = kinematicInversion(Pts.C1, A1, Pts.C2, A2, HR);
    let point4 = kinematicInversion(Pts.C1, A1, Pts.C4, A4, HR);
    let B1 = circumcenter(HR, point2, point4);
    if (!B1) return null;
    let rockerLen = dist(HR, B1);
    let lenAB = dist(A1, B1);
    let lenAC = dist(A1, Pts.C1);
    let alpha = angle(A1, Pts.C1) - angle(A1, B1);
    return {
        HC, HR, crankLen, rockerLen, lenAB, lenAC, alpha,
        A1, A2, A3, A4, point2, point4, constR, const_r, B1
    };
}

// --- Grashof Check ---
function isGrashof(crank, coupler, rocker, ground) {
    let links = [crank, coupler, rocker, ground].sort((a, b) => a - b);
    return (links[0] + links[3]) <= (links[1] + links[2]);
}

// --- Chunked Iterative Search Engine ---
function autoSearch() {
    isSolving = true;
    searchStatus.innerText = "Searching... 0%";
    errorMsg.innerText = "";
    const sc = dist(Pts.C1, Pts.C3) || 100;
    const HRs = [], HCs = [], Rs = [], rs = [];
    for (let i = -2.5; i <= 2.5; i += 0.25) HRs.push(i);
    for (let i = -2.5; i <= 2.5; i += 0.25) HCs.push(i);
    for (let i = 0.5; i <= 3.5; i += 0.2) Rs.push(i * sc);
    for (let i = 0.5; i <= 3.5; i += 0.2) rs.push(i * sc);
    let bestConfig = null;
    let bestScore = -Infinity;
    let hrIndex = 0;

    function step() {
        const tStart = performance.now();
        while (hrIndex < HRs.length) {
            let t_HR = HRs[hrIndex];
            for (let t_HC of HCs) {
                for (let constR of Rs) {
                    for (let const_r of rs) {
                        let config = evaluateGraphical(constR, const_r, t_HR, t_HC);
                        if (!config) continue;
                        let groundLen = dist(config.HC, config.HR);
                        if (!isGrashof(config.crankLen, config.lenAB, config.rockerLen, groundLen)) continue;
                        let links = [config.crankLen, config.lenAB, config.rockerLen, groundLen];
                        let maxL = Math.max(...links), minL = Math.min(...links);
                        let score = -(maxL / (minL + 0.001)); 
                        if (score > bestScore) {
                            bestScore = score;
                            bestConfig = { constR, const_r, t_HR, t_HC };
                        }
                    }
                }
            }
            hrIndex++;
            if (performance.now() - tStart > 40) {
                let pct = Math.round((hrIndex / HRs.length) * 100);
                searchStatus.innerText = `Searching... ${pct}%`;
                setTimeout(step, 0);
                return;
            }
        }
        isSolving = false;
        if (bestConfig) {
            searchStatus.innerText = "Grashof Config Found!";
            document.getElementById('sliderR').value = bestConfig.constR;
            document.getElementById('sliderr').value = bestConfig.const_r;
            document.getElementById('sliderTHR').value = bestConfig.t_HR;
            document.getElementById('sliderTHC').value = bestConfig.t_HC;
            tracePoints = [];
            performSynthesis();
            setTimeout(() => { searchStatus.innerText = ""; }, 3000);
        } else {
            searchStatus.innerText = "No Grashof layout found. Try moving points.";
            setTimeout(() => { searchStatus.innerText = ""; }, 3000);
        }
    }
    setTimeout(step, 0);
}

document.getElementById('btnAutoSearch').addEventListener('click', autoSearch);

// --- Master UI Controller ---
function performSynthesis() {
    let constR = parseFloat(document.getElementById('sliderR').value);
    let const_r = parseFloat(document.getElementById('sliderr').value);
    let t_HR = parseFloat(document.getElementById('sliderTHR').value);
    let t_HC = parseFloat(document.getElementById('sliderTHC').value);

    document.getElementById('valR').innerText = constR.toFixed(1);
    document.getElementById('valr').innerText = const_r.toFixed(1);
    document.getElementById('valTHR').innerText = t_HR.toFixed(2);
    document.getElementById('valTHC').innerText = t_HC.toFixed(2);

    const method = document.getElementById('methodToggle').value;
    try {
        errorMsg.innerText = "";
        sys = null;

        if (method === 'graphical') {
            sys = evaluateGraphical(constR, const_r, t_HR, t_HC);
            if (!sys) throw new Error("Geometry Broken: Circles don't intersect or points collinear.");
        } else {
            let d2r = Math.PI / 180;
            let phi = [
                0, 
                parseFloat(document.getElementById('slPhi2').value)*d2r, 
                parseFloat(document.getElementById('slPhi3').value)*d2r, 
                parseFloat(document.getElementById('slPhi4').value)*d2r
            ];
            let gamL = parseFloat(document.getElementById('slGamL').value)*d2r;
            let gamR = parseFloat(document.getElementById('slGamR').value)*d2r;
            
            let ptsArr = [C(Pts.C1.x, Pts.C1.y), C(Pts.C2.x, Pts.C2.y), C(Pts.C3.x, Pts.C3.y), C(Pts.C4.x, Pts.C4.y)];

            let leftDyad = synthesizeDyad(ptsArr, phi, gamL);
            let rightDyad = synthesizeDyad(ptsArr, phi, gamR);

            if (!leftDyad || !rightDyad) throw new Error("Analytical: No real solution for these angles.");

            let HC = { x: leftDyad.ground.r, y: leftDyad.ground.i };
            let A1 = { x: HC.x + leftDyad.crankVec.r, y: HC.y + leftDyad.crankVec.i };
            
            let HR = { x: rightDyad.ground.r, y: rightDyad.ground.i };
            let B1 = { x: HR.x + rightDyad.crankVec.r, y: HR.y + rightDyad.crankVec.i };

            sys = {
                HC, HR, 
                crankLen: dist(HC, A1), 
                rockerLen: dist(HR, B1), 
                lenAB: dist(A1, B1), 
                lenAC: dist(A1, Pts.C1), 
                alpha: angle(A1, Pts.C1) - angle(A1, B1),
                A1, B1 
            };
        }

        if (!sys || isNaN(sys.HC.x) || isNaN(sys.HR.x) || isNaN(sys.crankLen)) {
            throw new Error("Geometry Broken: Math generated non-real numbers.");
        }

        if (!draggedPoint && !isSolving) {
            crankAngle = angle(sys.HC, sys.A1); 
            lastB = sys.B1;
            tracePoints = [];
        }

        if (!isSolving) {
            fullTrajectory = [];
            let tAngle = angle(sys.HC, sys.A1);
            let tDir = 1;
            let tB = sys.B1;
            for(let i=0; i<800; i++) {
                tAngle -= (0.02 * tDir);
                let tA = { x: sys.HC.x + sys.crankLen * Math.cos(tAngle), y: sys.HC.y + sys.crankLen * Math.sin(tAngle) };
                let tB_opts = circleIntersections(tA, sys.lenAB, sys.HR, sys.rockerLen);
                if (!tB_opts) {
                    tDir *= -1;
                    tAngle -= (0.02 * tDir * 2);
                    tA = { x: sys.HC.x + sys.crankLen * Math.cos(tAngle), y: sys.HC.y + sys.crankLen * Math.sin(tAngle) };
                    tB_opts = circleIntersections(tA, sys.lenAB, sys.HR, sys.rockerLen);
                    if (!tB_opts) break;
                }
                tB = (tB && dist(tB_opts[0], tB) < dist(tB_opts[1], tB)) ? tB_opts[0] : tB_opts[1];
                let tcAngle = angle(tA, tB);
                let tCp = { x: tA.x + sys.lenAC * Math.cos(tcAngle + sys.alpha), y: tA.y + sys.lenAC * Math.sin(tcAngle + sys.alpha) };
                fullTrajectory.push(tCp);
            }
        }

        log.innerText = `Geometry Valid.\nPhysical Links:\nCrank: ${sys.crankLen.toFixed(1)}\nRocker: ${sys.rockerLen.toFixed(1)}`;

        const trySetTxt = (id, txt) => { let el = document.getElementById(id); if (el) el.innerText = txt; };
        trySetTxt('cHC', `${sys.HC.x.toFixed(1)}, ${sys.HC.y.toFixed(1)}`);
        trySetTxt('cHR', `${sys.HR.x.toFixed(1)}, ${sys.HR.y.toFixed(1)}`);
        trySetTxt('cC1', `${Pts.C1.x.toFixed(1)}, ${Pts.C1.y.toFixed(1)}`);
        trySetTxt('cC2', `${Pts.C2.x.toFixed(1)}, ${Pts.C2.y.toFixed(1)}`);
        trySetTxt('cC3', `${Pts.C3.x.toFixed(1)}, ${Pts.C3.y.toFixed(1)}`);
        trySetTxt('cC4', `${Pts.C4.x.toFixed(1)}, ${Pts.C4.y.toFixed(1)}`);

    } catch (err) {
        sys = null;
        errorMsg.innerText = err.message;
        log.innerText = "System halted.";
    }
}

// --- Drawing Loop ---
function animate() {
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    ctx.save();
    ctx.translate(offsetX, offsetY);
    ctx.scale(scale, scale);

    ctx.strokeStyle = 'rgba(255, 255, 255, 0.06)';
    ctx.lineWidth = 1 / scale;

    let left = -offsetX / scale;
    let right = (canvas.width - offsetX) / scale;
    let top = -offsetY / scale;
    let bottom = (canvas.height - offsetY) / scale;

    let firstX = left - (left % 50);
    let firstY = top - (top % 50);

    for (let i = firstX - 50; i < right + 50; i += 50) {
        ctx.beginPath(); ctx.moveTo(i, top); ctx.lineTo(i, bottom); ctx.stroke();
    }
    for (let i = firstY - 50; i < bottom + 50; i += 50) {
        ctx.beginPath(); ctx.moveTo(left, i); ctx.lineTo(right, i); ctx.stroke();
    }

    const checkConstEl = document.getElementById('checkConst');
    const showConst = checkConstEl ? checkConstEl.checked : false;

    if (showConst && sys) {
        ctx.save();
        ctx.setLineDash([5, 5]);
        ctx.lineWidth = 2 / scale;

        function drawCircle(center, radius, color) {
            if (!center || radius === undefined || isNaN(center.x) || isNaN(radius)) return;
            ctx.strokeStyle = color; ctx.beginPath();
            ctx.arc(center.x, center.y, radius, 0, Math.PI * 2); ctx.stroke();
        }

        if (sys.constR !== undefined) drawCircle(sys.HR, sys.constR, 'rgba(234, 179, 8, 0.2)'); 
        drawCircle(sys.HC, sys.crankLen, 'rgba(234, 179, 8, 0.2)'); 
        [Pts.C1, Pts.C2, Pts.C3, Pts.C4].forEach(p => drawCircle(p, sys.const_r, 'rgba(16, 185, 129, 0.15)'));
        drawCircle(sys.HR, sys.rockerLen, 'rgba(14, 165, 233, 0.15)');

        ctx.setLineDash([]);

        function dotLabel(p, label) {
            if (!p) return;
            ctx.beginPath(); ctx.arc(p.x, p.y, 4, 0, Math.PI * 2);
            ctx.fillStyle = 'rgba(255, 255, 255, 0.5)'; ctx.fill();
            ctx.fillStyle = 'rgba(255, 255, 255, 0.7)';
            ctx.font = "12px sans-serif";
            ctx.fillText(label, p.x + 8, p.y - 8);
        }

        if(sys.A2) {
            dotLabel(sys.A1, "A1"); dotLabel(sys.A2, "A2");
            dotLabel(sys.A3, "A3"); dotLabel(sys.A4, "A4");
            dotLabel(sys.point2, "Pt2 (HR')"); dotLabel(sys.point4, "Pt4 (HR'')");
        }
        ctx.restore();
    }

    const cColors = ['#ec4899', '#a855f7', '#3b82f6', '#10b981']; // Pink, Purple, Blue, Emerald
    [Pts.C1, Pts.C2, Pts.C3, Pts.C4].forEach((p, i) => {
        ctx.beginPath(); ctx.arc(p.x, p.y, 8, 0, Math.PI * 2);
        ctx.fillStyle = draggedPoint === p ? '#fde047' : cColors[i];
        ctx.fill(); ctx.strokeStyle = '#fafafa'; ctx.lineWidth = 2; ctx.stroke();

        ctx.fillStyle = cColors[i]; ctx.font = "bold 14px sans-serif";
        ctx.fillText("C" + (i + 1), p.x + 12, p.y - 12);
    });

    if (sys && !isSolving) {
        if (isPlaying) {
            const speedEl = document.getElementById('sliderSpeed');
            let speed = speedEl ? parseFloat(speedEl.value) : 0.03;
            crankAngle -= (speed * rotationDir);
        }

        let A = { x: sys.HC.x + sys.crankLen * Math.cos(crankAngle), y: sys.HC.y + sys.crankLen * Math.sin(crankAngle) };
        let B_opts = circleIntersections(A, sys.lenAB, sys.HR, sys.rockerLen);
        let B = null;

        if (!B_opts) {
            rotationDir *= -1;
            let speed = parseFloat(document.getElementById('sliderSpeed').value);
            crankAngle -= (speed * rotationDir * 2);
            A = { x: sys.HC.x + sys.crankLen * Math.cos(crankAngle), y: sys.HC.y + sys.crankLen * Math.sin(crankAngle) };
            B_opts = circleIntersections(A, sys.lenAB, sys.HR, sys.rockerLen);
            B = B_opts ? B_opts[0] : (lastB || sys.HR);
        } else {
            B = (lastB && dist(B_opts[0], lastB) < dist(B_opts[1], lastB)) ? B_opts[0] : B_opts[1];
            lastB = B;
        }

        let couplerBaseAngle = angle(A, B);
        let Cp = { x: A.x + sys.lenAC * Math.cos(couplerBaseAngle + sys.alpha), y: A.y + sys.lenAC * Math.sin(couplerBaseAngle + sys.alpha) };

        document.getElementById('cA').innerText = `${A.x.toFixed(1)}, ${A.y.toFixed(1)}`;
        document.getElementById('cB').innerText = `${B.x.toFixed(1)}, ${B.y.toFixed(1)}`;
        document.getElementById('cC').innerText = `${Cp.x.toFixed(1)}, ${Cp.y.toFixed(1)}`;

        if (fullTrajectory && fullTrajectory.length > 1) {
            ctx.beginPath();
            ctx.moveTo(fullTrajectory[0].x, fullTrajectory[0].y);
            for (let i = 1; i < fullTrajectory.length; i++) {
                ctx.lineTo(fullTrajectory[i].x, fullTrajectory[i].y);
            }
            ctx.strokeStyle = 'rgba(45, 212, 191, 0.25)';
            ctx.lineWidth = 2;
            ctx.stroke();
        }

        if (isPlaying) tracePoints.push(Cp);
        if (tracePoints.length > 150) tracePoints.shift();

        if (tracePoints.length > 1) {
            for (let i = 1; i < tracePoints.length; i++) {
                ctx.beginPath(); ctx.moveTo(tracePoints[i - 1].x, tracePoints[i - 1].y); ctx.lineTo(tracePoints[i].x, tracePoints[i].y);
                ctx.strokeStyle = `rgba(45, 212, 191, ${i / tracePoints.length})`;
                ctx.lineWidth = 4; ctx.stroke();
            }
        }

        ctx.lineCap = "round"; ctx.lineJoin = "round";

        ctx.strokeStyle = '#52525b'; ctx.lineWidth = 6;
        ctx.beginPath(); ctx.moveTo(sys.HC.x, sys.HC.y); ctx.lineTo(sys.HR.x, sys.HR.y); ctx.stroke();

        ctx.strokeStyle = '#eab308'; ctx.lineWidth = 6;
        ctx.beginPath(); ctx.moveTo(sys.HC.x, sys.HC.y); ctx.lineTo(A.x, A.y); ctx.stroke();

        ctx.strokeStyle = '#0ea5e9'; ctx.lineWidth = 6;
        ctx.beginPath(); ctx.moveTo(sys.HR.x, sys.HR.y); ctx.lineTo(B.x, B.y); ctx.stroke();

        ctx.beginPath(); ctx.moveTo(A.x, A.y); ctx.lineTo(B.x, B.y); ctx.lineTo(Cp.x, Cp.y); ctx.closePath();
        ctx.fillStyle = 'rgba(20, 184, 166, 0.15)'; ctx.fill();
        ctx.strokeStyle = '#14b8a6'; ctx.lineWidth = 3; ctx.stroke();

        function drawLabelNode(p, color, label, ox, oy) {
            ctx.beginPath(); ctx.arc(p.x, p.y, 6, 0, Math.PI * 2);
            ctx.fillStyle = color; ctx.fill();
            ctx.lineWidth = 2; ctx.strokeStyle = '#09090b'; ctx.stroke();
            ctx.fillStyle = color; ctx.font = "bold 15px sans-serif";
            ctx.fillText(label, p.x + ox, p.y + oy);
        }

        drawLabelNode(sys.HC, '#f97316', "HC", -30, 5); // Orange
        drawLabelNode(sys.HR, '#ef4444', "HR", 12, 5); // Red
        drawLabelNode(A, '#eab308', "A", -15, -15);
        drawLabelNode(B, '#0ea5e9', "B", 12, -10);
        drawLabelNode(Cp, '#14b8a6', "C", 12, -10);
    }

    ctx.restore();
    requestAnimationFrame(animate);
}

['sliderR', 'sliderr', 'sliderTHR', 'sliderTHC'].forEach(id => {
    document.getElementById(id).addEventListener('input', () => { 
        if (!isSolving) { tracePoints = []; performSynthesis(); }
    });
});

document.getElementById('btnPlay').addEventListener('click', () => {
    isPlaying = !isPlaying;
    document.getElementById('btnPlay').innerText = isPlaying ? "Pause Rotation" : "Play Rotation";
});
document.getElementById('btnClear').addEventListener('click', () => { tracePoints = []; });
document.getElementById('methodToggle').addEventListener('change', (e) => {
    document.getElementById('graphicalControls').style.display = e.target.value === 'graphical' ? 'block' : 'none';
    document.getElementById('analyticalControls').style.display = e.target.value === 'analytical' ? 'block' : 'none';
    tracePoints = []; performSynthesis();
});

['slPhi2', 'slPhi3', 'slPhi4', 'slGamL', 'slGamR'].forEach(id => {
    document.getElementById(id).addEventListener('input', (e) => { 
        document.getElementById('val' + id.substring(2)).innerText = e.target.value;
        tracePoints = []; performSynthesis(); 
    });
});

performSynthesis();
animate();

