'use strict';

// ============================================================================
// Pure 6-DOF Rigid-Body + 4-Cable Unilateral Tension Physics (Browser & Node)
// ============================================================================
const DEG = Math.PI / 180;

// 3 equilateral triangle face angles (rotated 18 deg for 3/4 separation of all 4 cables!)
const TRI_BASE_DEG = 18;
const VERT_ANGLES = Object.freeze([
  TRI_BASE_DEG * DEG,
  (TRI_BASE_DEG + 120) * DEG,
  (TRI_BASE_DEG + 240) * DEG
]);

const GEOM = Object.freeze({
  deskY: -0.92,
  botPlateCenterY: -0.878,
  plateHalfH: 0.042,
  plateApothem: 0.37,
  plateCornerCut: 0.61,
  topEqY: 0.78,
  rCableRing: 0.54,
  rStrut: 0.036,
  rCable: 0.0095,
  // Lower grounded cantilever mast (rises on left-rear, overhangs center at Y = +0.245)
  lowRoot: Object.freeze([-0.37, -0.836, -0.14]),
  lowKnee: Object.freeze([-0.40, 0.325, -0.12]),
  lowTip: Object.freeze([0.0, 0.255, 0.0]),
  lowAnchor0: Object.freeze([0.0, 0.235, 0.0]),
  // Upper floating inverted cantilever hook (local to upper COM at [0, 0.78, 0]; descends on right-front!)
  upRootLocal: Object.freeze([0.37, -0.042, 0.14]),
  upKneeLocal: Object.freeze([0.40, -1.075, 0.12]),
  upTipLocal: Object.freeze([0.0, -1.005, 0.0]),
  upAnchor0Local: Object.freeze([0.0, -0.985, 0.0]) // World eq = [0, -0.205, 0] -> 0.440 below lowAnchor0!
});

const FINISH_PRESETS = Object.freeze([
  { id: 'silver', labelKey: 'finishSilver', toastKey: 'finishSilverToast' },
  { id: 'walnut', labelKey: 'finishWalnut', toastKey: 'finishWalnutToast' },
  { id: 'titanium', labelKey: 'finishTitanium', toastKey: 'finishTitaniumToast' }
]);

// Fixed lower anchors a_i (i=0: central upper hook tip; i=1..3: perimeter base top anchors)
const FIXED_ANCHORS = Object.freeze([
  GEOM.lowAnchor0,
  ...VERT_ANGLES.map(a => Object.freeze([
    GEOM.rCableRing * Math.cos(a),
    GEOM.botPlateCenterY + GEOM.plateHalfH,
    GEOM.rCableRing * Math.sin(a)
  ]))
]);

// Local upper-body anchors u_i relative to upper COM (equilibrium COM = [0, 0.78, 0])
const LOCAL_UPPER_ANCHORS = Object.freeze([
  GEOM.upAnchor0Local,
  ...VERT_ANGLES.map(a => Object.freeze([
    GEOM.rCableRing * Math.cos(a),
    -GEOM.plateHalfH,
    GEOM.rCableRing * Math.sin(a)
  ]))
]);

const MASS = 1.0;
const GRAVITY = 9.8;
const INERTIA_DIAG = Object.freeze([0.24, 0.28, 0.24]);
const K_CENTRAL = 1550.0;
const K_OUTER = 720.0;
const C_CABLE = 7.8;
const PRETENSION_OUTER = 13.5;
const PRETENSION_CENTRAL = MASS * GRAVITY + 3.0 * PRETENSION_OUTER; // Exact static vertical force balance!

// Exact equilibrium cable lengths & unstretched rest lengths L0_i
const EQ_LENGTHS = Object.freeze(FIXED_ANCHORS.map((a, i) => {
  const bEq = [
    LOCAL_UPPER_ANCHORS[i][0],
    GEOM.topEqY + LOCAL_UPPER_ANCHORS[i][1],
    LOCAL_UPPER_ANCHORS[i][2]
  ];
  return Math.hypot(a[0] - bEq[0], a[1] - bEq[1], a[2] - bEq[2]);
}));

const REST_LENGTHS = Object.freeze([
  EQ_LENGTHS[0] - PRETENSION_CENTRAL / K_CENTRAL,
  EQ_LENGTHS[1] - PRETENSION_OUTER / K_OUTER,
  EQ_LENGTHS[2] - PRETENSION_OUTER / K_OUTER,
  EQ_LENGTHS[3] - PRETENSION_OUTER / K_OUTER
]);

function clamp(v, lo, hi) {
  return v < lo ? lo : v > hi ? hi : v;
}

function add3(a, b) {
  return [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
}

function sub3(a, b) {
  return [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
}

function scale3(a, s) {
  return [a[0] * s, a[1] * s, a[2] * s];
}

function dot3(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

function cross3(a, b) {
  return [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0]
  ];
}

// Exact 3D Rodrigues rotation matrix from rotation vector r = [rx, ry, rz]
function rotMatrixFromVec(r) {
  const rx = r[0], ry = r[1], rz = r[2];
  const th = Math.hypot(rx, ry, rz);
  if (th < 1e-7) {
    return [
      [1, -rz, ry],
      [rz, 1, -rx],
      [-ry, rx, 1]
    ];
  }
  const kx = rx / th, ky = ry / th, kz = rz / th;
  const c = Math.cos(th), s = Math.sin(th), v = 1 - c;
  return [
    [kx * kx * v + c, kx * ky * v - kz * s, kx * kz * v + ky * s],
    [ky * kx * v + kz * s, ky * ky * v + c, ky * kz * v - kx * s],
    [kz * kx * v - ky * s, kz * ky * v + kx * s, kz * kz * v + c]
  ];
}

function matMulVec(M, u) {
  return [
    M[0][0] * u[0] + M[0][1] * u[1] + M[0][2] * u[2],
    M[1][0] * u[0] + M[1][1] * u[1] + M[1][2] * u[2],
    M[2][0] * u[0] + M[2][1] * u[1] + M[2][2] * u[2]
  ];
}

class TensegritySim {
  constructor() {
    this.state = {
      finishIndex: 0,
      pos: [0, GEOM.topEqY, 0],
      vel: [0, 0, 0],
      rot: [0, 0, 0],
      angVel: [0, 0, 0],
      // Transverse plucked standing-wave state for each of the 4 steel cables
      cableVibPos: [0, 0, 0, 0],
      cableVibVel: [0, 0, 0, 0],
      tensions: [PRETENSION_CENTRAL, PRETENSION_OUTER, PRETENSION_OUTER, PRETENSION_OUTER],
      slacks: [0, 0, 0, 0],
      grabbed: false,
      grabTargetDelta: [0, 0, 0],
      grabTargetRot: [0, 0, 0],
      pluckEvents: [], // [{ index, tension, strength }] consumed by WebAudio
      atRest: true
    };
  }

  getFinish() {
    return FINISH_PRESETS[this.state.finishIndex] || FINISH_PRESETS[0];
  }

  setFinishIndex(idx) {
    this.state.finishIndex = ((idx % FINISH_PRESETS.length) + FINISH_PRESETS.length) % FINISH_PRESETS.length;
  }

  settleEquilibrium() {
    this.state.pos = [0, GEOM.topEqY, 0];
    this.state.vel = [0, 0, 0];
    this.state.rot = [0, 0, 0];
    this.state.angVel = [0, 0, 0];
    this.state.cableVibPos = [0, 0, 0, 0];
    this.state.cableVibVel = [0, 0, 0, 0];
    this.state.tensions = [PRETENSION_CENTRAL, PRETENSION_OUTER, PRETENSION_OUTER, PRETENSION_OUTER];
    this.state.slacks = [0, 0, 0, 0];
    this.state.grabbed = false;
    this.state.pluckEvents.length = 0;
    this.state.atRest = true;
  }

  // Signature downward-press + twist impulse demonstrating slack outer cables & elastic rebound!
  pressAndRebound() {
    this.state.grabbed = false;
    this.state.pos[1] = Math.max(GEOM.topEqY - 0.055, this.state.pos[1] - 0.042);
    this.state.vel[0] += 0.16;
    this.state.vel[1] -= 0.42;
    this.state.rot[2] -= 0.075;
    this.state.angVel[1] += 1.45;
    this.state.angVel[0] += 0.65;
    this.pluckCable(0, 0.85);
    this.pluckCable(1, 0.55);
    this.state.atRest = false;
  }

  pluckCable(idx, strength = 0.8) {
    if (idx < 0 || idx > 3) return;
    const amp = clamp(strength, 0.15, 1.2);
    this.state.cableVibVel[idx] = clamp(this.state.cableVibVel[idx] + amp * 0.42, -0.7, 0.7);
    this.state.atRest = false;
    if (this.state.pluckEvents.length < 6) {
      this.state.pluckEvents.push({
        index: idx,
        tension: this.state.tensions[idx],
        strength: amp
      });
    }
  }

  beginTableGrab() {
    this.state.grabbed = true;
    this.state.grabTargetDelta = [
      this.state.pos[0],
      this.state.pos[1] - GEOM.topEqY,
      this.state.pos[2]
    ];
    this.state.grabTargetRot = [...this.state.rot];
    this.state.atRest = false;
  }

  updateTableGrab(dxWorld, dyWorld, yawTwist, tiltZ) {
    if (!this.state.grabbed) return;
    this.state.grabTargetDelta = [
      clamp(dxWorld, -0.14, 0.14),
      clamp(dyWorld, -0.12, 0.06),
      0
    ];
    this.state.grabTargetRot = [
      clamp(-dyWorld * 0.08, -0.18, 0.18),
      clamp(yawTwist, -0.34, 0.34),
      clamp(tiltZ, -0.24, 0.24)
    ];
    this.state.atRest = false;
  }

  endTableGrab() {
    if (!this.state.grabbed) return;
    this.state.grabbed = false;
    // Trigger subtle cable tension acoustic snap when released from a displaced pose
    const disp = Math.hypot(
      this.state.pos[0],
      this.state.pos[1] - GEOM.topEqY,
      this.state.rot[1] * 0.3,
      this.state.rot[2] * 0.3
    );
    if (disp > 0.012) {
      this.pluckCable(0, clamp(disp * 8.0, 0.25, 0.9));
    }
    this.state.atRest = false;
  }

  _evalForces(pos, vel, rot, angVel) {
    const R = rotMatrixFromVec(rot);
    let fx = 0;
    let fy = -MASS * GRAVITY;
    let fz = 0;
    let tx = 0;
    let ty = 0;
    let tz = 0;
    const tensions = [0, 0, 0, 0];
    const slacks = [0, 0, 0, 0];

    for (let i = 0; i < 4; i++) {
      const a = FIXED_ANCHORS[i];
      const rArm = matMulVec(R, LOCAL_UPPER_ANCHORS[i]);
      const b = add3(pos, rArm);
      const bVel = add3(vel, cross3(angVel, rArm));

      const diff = sub3(a, b); // vector from upper body anchor b toward fixed base anchor a
      const L = Math.hypot(diff[0], diff[1], diff[2]) || 1e-6;
      const dir = [diff[0] / L, diff[1] / L, diff[2] / L];

      // Rate of stretch dL/dt = -dot(bVel, dir)
      const Ldot = -dot3(bVel, dir);
      const stretch = L - REST_LENGTHS[i];
      const k = i === 0 ? K_CENTRAL : K_OUTER;

      if (stretch > 0) {
        // Unilateral tension-only steel cable!
        const T = Math.max(0, k * stretch + C_CABLE * Ldot);
        tensions[i] = T;
        slacks[i] = 0;
        const fCable = scale3(dir, T);
        fx += fCable[0];
        fy += fCable[1];
        fz += fCable[2];
        const tau = cross3(rArm, fCable);
        tx += tau[0];
        ty += tau[1];
        tz += tau[2];
      } else {
        // Cable is slack (< L0): zero tensile/compressive push, exhibits gentle slack bow!
        tensions[i] = 0;
        slacks[i] = Math.min(0.12, -stretch);
      }
    }

    // Soft hand spring while user is holding & pressing/twisting the floating platform
    if (this.state.grabbed) {
      const targetP = [
        this.state.grabTargetDelta[0],
        GEOM.topEqY + this.state.grabTargetDelta[1],
        this.state.grabTargetDelta[2]
      ];
      const kHandPos = 3400.0;
      const cHandPos = 96.0;
      fx += kHandPos * (targetP[0] - pos[0]) - cHandPos * vel[0];
      fy += kHandPos * (targetP[1] - pos[1]) - cHandPos * vel[1];
      fz += kHandPos * (targetP[2] - pos[2]) - cHandPos * vel[2];

      const kHandRot = 85.0;
      const cHandRot = 9.5;
      tx += kHandRot * (this.state.grabTargetRot[0] - rot[0]) - cHandRot * angVel[0];
      ty += kHandRot * (this.state.grabTargetRot[1] - rot[1]) - cHandRot * angVel[1];
      tz += kHandRot * (this.state.grabTargetRot[2] - rot[2]) - cHandRot * angVel[2];
    }

    // Subtle structural air & braided-wire hysteresis damping
    fx -= 1.85 * vel[0];
    fy -= 1.65 * vel[1];
    fz -= 1.85 * vel[2];
    tx -= 0.44 * angVel[0];
    ty -= 0.58 * angVel[1];
    tz -= 0.44 * angVel[2];

    return {
      acc: [fx / MASS, fy / MASS, fz / MASS],
      angAcc: [tx / INERTIA_DIAG[0], ty / INERTIA_DIAG[1], tz / INERTIA_DIAG[2]],
      tensions,
      slacks
    };
  }

  step(dt) {
    if (!Number.isFinite(dt) || dt <= 0) return;
    const clampedDt = Math.min(dt, 0.04);
    const subSteps = 8; // High-rate RK2/Verlet sub-stepping for stiff steel cables (k = 1550 N/m)
    const h = clampedDt / subSteps;

    let lastEval = null;
    for (let s = 0; s < subSteps; s++) {
      const p0 = this.state.pos;
      const v0 = this.state.vel;
      const r0 = this.state.rot;
      const w0 = this.state.angVel;

      const k1 = this._evalForces(p0, v0, r0, w0);
      const pMid = [p0[0] + 0.5 * h * v0[0], p0[1] + 0.5 * h * v0[1], p0[2] + 0.5 * h * v0[2]];
      const vMid = [v0[0] + 0.5 * h * k1.acc[0], v0[1] + 0.5 * h * k1.acc[1], v0[2] + 0.5 * h * k1.acc[2]];
      const rMid = [r0[0] + 0.5 * h * w0[0], r0[1] + 0.5 * h * w0[1], r0[2] + 0.5 * h * w0[2]];
      const wMid = [w0[0] + 0.5 * h * k1.angAcc[0], w0[1] + 0.5 * h * k1.angAcc[1], w0[2] + 0.5 * h * k1.angAcc[2]];

      const k2 = this._evalForces(pMid, vMid, rMid, wMid);
      const prevSlacks = this.state.slacks;

      this.state.pos = [
        clamp(p0[0] + h * vMid[0], -0.28, 0.28),
        clamp(p0[1] + h * vMid[1], GEOM.topEqY - 0.22, GEOM.topEqY + 0.16),
        clamp(p0[2] + h * vMid[2], -0.28, 0.28)
      ];
      this.state.vel = [
        clamp(v0[0] + h * k2.acc[0], -4.5, 4.5),
        clamp(v0[1] + h * k2.acc[1], -4.5, 4.5),
        clamp(v0[2] + h * k2.acc[2], -4.5, 4.5)
      ];
      this.state.rot = [
        clamp(r0[0] + h * wMid[0], -0.45, 0.45),
        clamp(r0[1] + h * wMid[1], -0.55, 0.55),
        clamp(r0[2] + h * wMid[2], -0.45, 0.45)
      ];
      this.state.angVel = [
        clamp(w0[0] + h * k2.angAcc[0], -9.0, 9.0),
        clamp(w0[1] + h * k2.angAcc[1], -9.0, 9.0),
        clamp(w0[2] + h * k2.angAcc[2], -9.0, 9.0)
      ];

      // Detect slack -> taut cable snap to excite natural transverse string shimmer!
      for (let i = 0; i < 4; i++) {
        if (prevSlacks[i] > 0.002 && k2.slacks[i] === 0 && k2.tensions[i] > 4.0) {
          this.state.cableVibVel[i] = clamp(this.state.cableVibVel[i] + 0.18, -0.5, 0.5);
          if (this.state.pluckEvents.length < 6) {
            this.state.pluckEvents.push({ index: i, tension: k2.tensions[i], strength: 0.42 });
          }
        }
      }

      this.state.tensions = k2.tensions;
      this.state.slacks = k2.slacks;
      lastEval = k2;

      // Update transverse standing-wave vibration of each steel cable (frequency scales with sqrt(Tension))
      for (let i = 0; i < 4; i++) {
        const tens = Math.max(2.0, this.state.tensions[i]);
        const omegaStr = (i === 0 ? 52.0 : 38.0) * Math.sqrt(tens / 15.0);
        const x = this.state.cableVibPos[i];
        const v = this.state.cableVibVel[i];
        const aStr = -omegaStr * omegaStr * x - 4.8 * v;
        this.state.cableVibVel[i] = v + aStr * h;
        this.state.cableVibPos[i] = clamp(x + this.state.cableVibVel[i] * h, -0.028, 0.028);
      }
    }

    const posErr = Math.hypot(
      this.state.pos[0],
      this.state.pos[1] - GEOM.topEqY,
      this.state.pos[2]
    );
    const velNorm = Math.hypot(this.state.vel[0], this.state.vel[1], this.state.vel[2]);
    const rotErr = Math.hypot(this.state.rot[0], this.state.rot[1], this.state.rot[2]);
    const angNorm = Math.hypot(this.state.angVel[0], this.state.angVel[1], this.state.angVel[2]);
    const vibNorm = Math.max(
      Math.abs(this.state.cableVibPos[0]) + Math.abs(this.state.cableVibVel[0]) * 0.02,
      Math.abs(this.state.cableVibPos[1]) + Math.abs(this.state.cableVibVel[1]) * 0.02,
      Math.abs(this.state.cableVibPos[2]) + Math.abs(this.state.cableVibVel[2]) * 0.02,
      Math.abs(this.state.cableVibPos[3]) + Math.abs(this.state.cableVibVel[3]) * 0.02
    );

    if (
      !this.state.grabbed &&
      posErr < 0.00035 &&
      velNorm < 0.0012 &&
      rotErr < 0.0006 &&
      angNorm < 0.002 &&
      vibNorm < 0.00025
    ) {
      this.settleEquilibrium();
    } else if (lastEval) {
      this.state.atRest = false;
    }
  }

  computeKinematics() {
    const R = rotMatrixFromVec(this.state.rot);
    // Rows of R^T (= columns of R, i.e. world-to-local axes for shader dot products!)
    const localAxisX = [R[0][0], R[1][0], R[2][0]];
    const localAxisY = [R[0][1], R[1][1], R[2][1]];
    const localAxisZ = [R[0][2], R[1][2], R[2][2]];

    const toWorld = u => add3(this.state.pos, matMulVec(R, u));
    const upRoot = toWorld(GEOM.upRootLocal);
    const upKnee = toWorld(GEOM.upKneeLocal);
    const upTip = toWorld(GEOM.upTipLocal);

    const cables = [];
    for (let i = 0; i < 4; i++) {
      const a = FIXED_ANCHORS[i];
      const b = toWorld(LOCAL_UPPER_ANCHORS[i]);
      const mid = [
        0.5 * (a[0] + b[0]),
        0.5 * (a[1] + b[1]),
        0.5 * (a[2] + b[2])
      ];
      // Outward radial bow direction when slack + transverse pluck displacement!
      let outX = i === 0 ? 1.0 : mid[0];
      let outZ = i === 0 ? 0.25 : mid[2];
      const outLen = Math.hypot(outX, outZ) || 1;
      outX /= outLen;
      outZ /= outLen;

      // Sag bow amplitude from geometric chord slack: sag ~ sqrt(0.35 * L * slack)
      const slackBow = this.state.slacks[i] > 1e-5
        ? Math.min(0.085, Math.sqrt(0.38 * EQ_LENGTHS[i] * this.state.slacks[i]))
        : 0;
      const vib = this.state.cableVibPos[i];
      const bowPoint = [
        mid[0] + outX * (slackBow + vib),
        mid[1] - slackBow * 0.18,
        mid[2] + outZ * (slackBow * 0.65 - vib * 0.45)
      ];

      cables.push({
        a,
        b,
        mid: bowPoint,
        tension: this.state.tensions[i],
        slack: this.state.slacks[i]
      });
    }

    return {
      pos: this.state.pos,
      localAxisX,
      localAxisY,
      localAxisZ,
      lowRoot: GEOM.lowRoot,
      lowKnee: GEOM.lowKnee,
      lowTip: GEOM.lowTip,
      upRoot,
      upKnee,
      upTip,
      cables
    };
  }
}

if (typeof module !== 'undefined' && module.exports) {
  module.exports = {
    TensegritySim,
    FINISH_PRESETS,
    GEOM,
    FIXED_ANCHORS,
    REST_LENGTHS,
    PRETENSION_CENTRAL,
    PRETENSION_OUTER
  };
}

// ============================================================================
// Browser UI, WebGL 2 Loop-Free Analytical Raytracer, Canvas 2D & WebAudio
// ============================================================================
if (typeof window !== 'undefined' && typeof document !== 'undefined') (() => {
  const el = id => document.getElementById(id);
  const stage = el('stage');
  const chrome = el('chrome');
  const helpBtn = el('help');
  const dialog = el('helpDialog');
  const closeBtn = el('close');
  const pluckBtn = el('pluckBtn');
  const finishBtn = el('finishBtn');
  const finishState = el('finishState');
  const calmBtn = el('calmBtn');
  const soundBtn = el('soundBtn');
  const soundState = el('soundState');
  const soundWave1 = el('soundWave1');
  const soundWave2 = el('soundWave2');
  const soundSlash = el('soundSlash');
  const fullscreenBtn = el('fullscreenBtn');
  const fullscreenLabel = el('fullscreenLabel');
  const shareBtn = el('share');
  const language = el('language');
  const toastEl = el('toast');

  const storageKey = 'tensegrity-table.language';
  const finishPrefKey = 'tensegrity-table.finish';
  const soundPrefKey = 'tensegrity-table.sound';

  const sim = new TensegritySim();
  try {
    const savedFinish = Number(localStorage.getItem(finishPrefKey));
    if (Number.isInteger(savedFinish) && savedFinish >= 0 && savedFinish < FINISH_PRESETS.length) {
      sim.setFinishIndex(savedFinish);
    }
  } catch {}

  let soundEnabled = true;
  try {
    const savedSound = localStorage.getItem(soundPrefKey);
    if (savedSound !== null) soundEnabled = savedSound !== '0';
  } catch {}

  // =========================================================================
  // Localization (18 Languages, Zero-FOUC & RTL Sync — ZERO function t()!)
  // =========================================================================
  function pickLangTag(tag) {
    if (!tag || typeof tag !== 'string') return '';
    if (Object.prototype.hasOwnProperty.call(messages, tag)) return tag;
    const found = detectLanguage([tag], '');
    const base = tag.toLowerCase().replaceAll('_', '-').split('-')[0];
    if (base === 'zh' || Object.prototype.hasOwnProperty.call(messages, base)) return found;
    return '';
  }

  let choice = '';
  try {
    const qLang = pickLangTag(new URLSearchParams(location.search).get('lang'));
    if (qLang) choice = qLang;
    else choice = pickLangTag(localStorage.getItem(storageKey) || '');
  } catch {}

  function activeLangCode() {
    if (choice) return choice;
    const navList = (navigator.languages && navigator.languages.length)
      ? [navigator.languages[0]]
      : [navigator.language || 'en'];
    return detectLanguage(navList, 'en');
  }

  function currentMessages() {
    return messages[activeLangCode()] || messages.en;
  }

  let toastTimer = 0;
  function showToast(text, ms = 2100) {
    if (!toastEl || !text) return;
    clearTimeout(toastTimer);
    toastEl.textContent = text;
    if (typeof toastEl.showPopover === 'function') {
      try { toastEl.showPopover(); } catch { toastEl.classList.add('show'); }
    } else {
      toastEl.classList.add('show');
    }
    toastTimer = setTimeout(() => {
      toastEl.classList.remove('show');
      if (typeof toastEl.hidePopover === 'function') {
        try { toastEl.hidePopover(); } catch {}
      }
    }, ms);
  }

  const verText = typeof RELEASE === 'string' ? RELEASE : 'v001';
  if (el('version')) el('version').textContent = verText;
  if (el('dialogVersion')) el('dialogVersion').textContent = verText;

  if (language) {
    language.add(new Option('', 'auto'));
    for (const [code, text] of Object.entries(messages)) {
      language.add(new Option(text.name, code));
    }
  }

  function syncToggleLabels() {
    const msg = currentMessages();
    const fin = sim.getFinish();
    if (finishState) {
      finishState.textContent = msg[fin.labelKey] || msg.finishSilver;
    }
    if (soundBtn && soundState) {
      soundBtn.setAttribute('aria-pressed', soundEnabled ? 'true' : 'false');
      soundState.textContent = soundEnabled ? msg.soundOn : msg.soundOff;
      if (soundWave1) soundWave1.toggleAttribute('hidden', !soundEnabled);
      if (soundWave2) soundWave2.toggleAttribute('hidden', !soundEnabled);
      if (soundSlash) soundSlash.toggleAttribute('hidden', soundEnabled);
    }
    if (fullscreenBtn && fullscreenLabel) {
      const fsActive = Boolean(document.fullscreenElement || document.webkitFullscreenElement);
      fullscreenLabel.textContent = fsActive ? msg.fullscreenExit : msg.fullscreenEnter;
    }
  }

  function translate() {
    const code = activeLangCode();
    const msg = messages[code] || messages.en;
    document.documentElement.lang = code;
    document.documentElement.dir = code === 'ar' ? 'rtl' : 'ltr';
    document.title = msg.title;
    if (stage) stage.setAttribute('aria-label', msg.title);
    if (language && language.options[0]) {
      language.options[0].textContent = msg.auto;
      language.value = choice || 'auto';
    }
    for (const id of ['language', 'help', 'close']) {
      const node = el(id);
      if (node && msg[id]) node.setAttribute('aria-label', msg[id]);
    }
    for (const node of document.querySelectorAll('[data-text]')) {
      const key = node.dataset.text;
      if (msg[key]) node.textContent = msg[key];
    }
    syncToggleLabels();
    const moreApps = el('moreApps');
    if (moreApps && msg.moreAppsAria) moreApps.setAttribute('aria-label', msg.moreAppsAria);
    const fb = el('feedback');
    if (fb) {
      const params = new URLSearchParams({ app: 'tensegrity-table', v: verText, lang: code });
      fb.setAttribute('href', 'https://peterkuo.github.io/webApps/feedback/?' + params.toString());
    }
  }

  if (language) {
    language.onchange = () => {
      choice = pickLangTag(language.value);
      try {
        if (choice) localStorage.setItem(storageKey, choice);
        else localStorage.removeItem(storageKey);
      } catch {}
      if (location.protocol !== 'file:') {
        const url = new URL(location.href);
        url.searchParams.delete('lang');
        history.replaceState(null, '', url);
      }
      translate();
    };
  }
  window.addEventListener('languagechange', () => {
    if (!choice) translate();
  });

  // =========================================================================
  // Acoustic Steel-Cable Plucked Tension Harmonics Audio (R194)
  // =========================================================================
  let audioCtx = null;
  let audioMaster = null;
  let audioSession = 0;
  let userHasInteracted = false;

  function ensureAudio() {
    if (!soundEnabled || !userHasInteracted || document.hidden || sim.state.atRest) return;
    const Ctor = window.AudioContext || window.webkitAudioContext;
    if (!Ctor) return;
    if (!audioCtx) {
      try {
        const ctx = new Ctor();
        const master = ctx.createGain();
        master.gain.value = 0.48;
        master.connect(ctx.destination);
        audioCtx = ctx;
        audioMaster = master;
      } catch {
        audioCtx = null;
        audioMaster = null;
        return;
      }
    }
    if (audioCtx && audioCtx.state === 'suspended') {
      const mySession = ++audioSession;
      audioCtx.resume().then(() => {
        if (mySession !== audioSession || !soundEnabled || document.hidden || sim.state.atRest) {
          if (audioCtx && audioCtx.state === 'running') {
            audioCtx.suspend().catch(() => {});
          }
        }
      }).catch(() => {});
    }
  }

  function suspendAudio() {
    audioSession++;
    if (audioCtx && audioCtx.state === 'running') {
      audioCtx.suspend().catch(() => {});
    }
  }

  function closeAudio() {
    audioSession++;
    const ctx = audioCtx;
    audioCtx = null;
    audioMaster = null;
    if (ctx) {
      try { ctx.close().catch(() => {}); } catch {}
    }
  }

  function playPluckedWireNote(cableIdx, tension, strength) {
    if (!audioCtx || !audioMaster || audioCtx.state !== 'running' || !soundEnabled) return;
    const now = audioCtx.currentTime;
    // Pitch shifts dynamically with real instantaneous cable tension T_i (140 - 330 Hz)
    const baseScale = cableIdx === 0 ? 255 : (152 + cableIdx * 16);
    const refT = cableIdx === 0 ? PRETENSION_CENTRAL : PRETENSION_OUTER;
    const ratio = Math.sqrt(clamp(Math.max(3.0, tension) / refT, 0.35, 2.4));
    const f0 = clamp(baseScale * ratio, 128, 380);
    const amp = clamp(strength, 0.15, 1.0) * 0.055;

    try {
      // Fundamental + 2nd & 3rd steel wire harmonics + wooden/aluminium body thump
      const partials = [
        { mult: 1.0, weight: 1.0, decay: 0.62, type: 'triangle' },
        { mult: 2.003, weight: 0.42, decay: 0.38, type: 'sine' },
        { mult: 3.012, weight: 0.18, decay: 0.22, type: 'sine' }
      ];
      for (const p of partials) {
        const osc = audioCtx.createOscillator();
        const gain = audioCtx.createGain();
        osc.type = p.type;
        osc.frequency.setValueAtTime(f0 * p.mult, now);
        gain.gain.setValueAtTime(0.0001, now);
        gain.gain.linearRampToValueAtTime(amp * p.weight, now + 0.004);
        gain.gain.exponentialRampToValueAtTime(0.0001, now + p.decay);
        osc.connect(gain);
        gain.connect(audioMaster);
        osc.start(now);
        osc.stop(now + p.decay + 0.03);
      }
    } catch {}
  }

  function updateAudioFrame() {
    if (!soundEnabled || sim.state.atRest || document.hidden) {
      sim.state.pluckEvents.length = 0;
      return;
    }
    if (sim.state.pluckEvents.length > 0) {
      ensureAudio();
      while (sim.state.pluckEvents.length > 0) {
        const ev = sim.state.pluckEvents.shift();
        playPluckedWireNote(ev.index, ev.tension, ev.strength);
      }
    }
  }

  // =========================================================================
  // Shared 3D Perspective Camera (3/4 View Separating All 4 Cables & Center Gap)
  // =========================================================================
  function getCamera(w, h) {
    const aspect = (w || 1) / (h || 1);
    const ro = [0.16, 0.42, 4.75];
    const ta = [0.0, -0.04, 0.0];
    const dxC = ta[0] - ro[0];
    const dyC = ta[1] - ro[1];
    const dzC = ta[2] - ro[2];
    const camDist = Math.hypot(dxC, dyC, dzC) || 4.77;

    // Fit full vertical [-1.05, +1.02] AND horizontal [-1.05, +1.05] with generous gallery margin
    const focal = Math.min((0.5 * camDist) / 1.16, (0.5 * aspect * camDist) / 1.04);

    const fw = [dxC / camDist, dyC / camDist, dzC / camDist];
    const rLen = Math.hypot(fw[2], fw[0]) || 1;
    const rt = [-fw[2] / rLen, 0, fw[0] / rLen];
    const up = [
      rt[1] * fw[2] - rt[2] * fw[1],
      rt[2] * fw[0] - rt[0] * fw[2],
      rt[0] * fw[1] - rt[1] * fw[0]
    ];

    function project(wx, wy, wz) {
      const dx = wx - ro[0];
      const dy = wy - ro[1];
      const dz = wz - ro[2];
      const cz = dx * fw[0] + dy * fw[1] + dz * fw[2];
      if (cz <= 0.05) return { x: w * 0.5, y: h * 0.5, scale: 1 };
      const cx = dx * rt[0] + dy * rt[1] + dz * rt[2];
      const cy = dx * up[0] + dy * up[1] + dz * up[2];
      const ux = (cx / cz) * focal;
      const uy = (cy / cz) * focal;
      return {
        x: w * 0.5 + ux * h,
        y: h * 0.5 - uy * h,
        scale: (focal * h) / cz
      };
    }

    return { aspect, ro, ta, focal, fw, rt, up, project };
  }

  // =========================================================================
  // WebGL 2 Loop-Free 100% Analytical Tensegrity Sculpture Shader
  // =========================================================================
  const VERT_SRC = `#version 300 es
precision highp float;
const vec2 POS[3] = vec2[3](vec2(-1.0, -1.0), vec2(3.0, -1.0), vec2(-1.0, 3.0));
void main() {
  gl_Position = vec4(POS[gl_VertexID], 0.0, 1.0);
}`;

  // Precomputed 3 equilateral side normals in local plate XZ (angle = 18 + 60 + k*120 deg)
  const SIDE_N = [0, 1, 2].map(k => {
    const ang = (TRI_BASE_DEG + 60 + k * 120) * DEG;
    return [Math.cos(ang), Math.sin(ang)];
  });

  const FRAG_SRC = `#version 300 es
precision highp float;

uniform vec2 uRes;
uniform vec3 uCamPos;
uniform vec3 uCamFwd;
uniform vec3 uCamRight;
uniform vec3 uCamUp;
uniform float uFocal;
uniform int uFinish;
uniform vec3 uTopPos;
uniform vec3 uTopAxX;
uniform vec3 uTopAxY;
uniform vec3 uTopAxZ;
uniform vec3 uUpRoot;
uniform vec3 uUpKnee;
uniform vec3 uUpTip;
uniform vec3 uCableA[4];
uniform vec3 uCableMid[4];
uniform vec3 uCableB[4];
uniform float uAA;
uniform int uHasBg;
uniform sampler2D uBgSharp;
uniform sampler2D uBgBlur;
uniform float uBgBlurAmt;
uniform vec4 uBgUv;
uniform vec4 uObjTrans;
uniform vec3 uEnvAvg;
uniform vec3 uEnvTop;
uniform vec3 uEnvBot;

out vec4 fragColor;

const float DESK_Y = -0.92;
const float BOT_PLATE_Y = -0.878;
const float PLATE_HALF_H = 0.042;
const float PLATE_APOTHEM = 0.37;
const float PLATE_CORNER = 0.61;
const float R_STRUT = 0.036;

// Precomputed triangle side outward normals in local XZ (vertices at 18, 138, 258 deg)
const vec3 N_SIDE0 = vec3(${SIDE_N[0][0].toFixed(7)}, 0.0, ${SIDE_N[0][1].toFixed(7)});
const vec3 N_SIDE1 = vec3(${SIDE_N[1][0].toFixed(7)}, 0.0, ${SIDE_N[1][1].toFixed(7)});
const vec3 N_SIDE2 = vec3(${SIDE_N[2][0].toFixed(7)}, 0.0, ${SIDE_N[2][1].toFixed(7)});
const vec3 N_VERT0 = vec3(${Math.cos(VERT_ANGLES[0]).toFixed(7)}, 0.0, ${Math.sin(VERT_ANGLES[0]).toFixed(7)});
const vec3 N_VERT1 = vec3(${Math.cos(VERT_ANGLES[1]).toFixed(7)}, 0.0, ${Math.sin(VERT_ANGLES[1]).toFixed(7)});
const vec3 N_VERT2 = vec3(${Math.cos(VERT_ANGLES[2]).toFixed(7)}, 0.0, ${Math.sin(VERT_ANGLES[2]).toFixed(7)});

const vec3 LOW_ROOT = vec3(-0.37, -0.836, -0.14);
const vec3 LOW_KNEE = vec3(-0.40,  0.325, -0.12);
const vec3 LOW_TIP  = vec3( 0.00,  0.255,  0.00);

const int MAT_NONE = 0;
const int MAT_DESK = 1;
const int MAT_PLATE_BOT = 2;
const int MAT_PLATE_TOP = 3;
const int MAT_STRUT = 4;
const int MAT_FERRULE = 5;
const int MAT_CABLE = 6;

struct Hit {
  float t;
  vec3 n;
  int mat;
  vec3 axis;
  float axialU;
  vec3 localP;
};

float hash12(vec2 p) {
  vec3 p3 = fract(vec3(p.xyx) * 0.1031);
  p3 += dot(p3, p3.yzx + 33.33);
  return fract((p3.x + p3.y) * p3.z);
}

vec3 sampleRealBg(vec2 suv, float extraBlur) {
  vec2 iuv = clamp(suv * uBgUv.xy + uBgUv.zw, 0.001, 0.999);
  vec3 s = texture(uBgSharp, iuv).rgb;
  vec3 b = texture(uBgBlur, iuv).rgb;
  return mix(s, b, clamp(uBgBlurAmt + extraBlur, 0.0, 1.0));
}

bool clipSlab(vec3 ro, vec3 rd, vec3 pn, float d, inout float t0, inout float t1, inout vec3 n0) {
  float num = d - dot(ro, pn);
  float den = dot(rd, pn);
  if (abs(den) < 1e-8) return num >= 0.0;
  float t = num / den;
  if (den > 0.0) {
    t1 = min(t1, t);
  } else if (t > t0) {
    t0 = t;
    n0 = pn;
  }
  return t0 <= t1;
}

// Loop-free analytical chamfered equilateral triangular architectural plate in local space
void hitLocalTriPlate(vec3 roL, vec3 rdL, int matId, bool toWorldRot, inout Hit best) {
  float t0 = -1e6;
  float t1 = 1e6;
  vec3 n0 = vec3(0.0, 1.0, 0.0);
  const float INV_SQ2 = 0.70710678;
  float bevSide = (PLATE_HALF_H + PLATE_APOTHEM - 0.007) * INV_SQ2;

  if (!clipSlab(roL, rdL, vec3(0.0, 1.0, 0.0), PLATE_HALF_H, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, vec3(0.0, -1.0, 0.0), PLATE_HALF_H, t0, t1, n0)) return;

  if (!clipSlab(roL, rdL, N_SIDE0, PLATE_APOTHEM, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, N_SIDE1, PLATE_APOTHEM, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, N_SIDE2, PLATE_APOTHEM, t0, t1, n0)) return;

  if (!clipSlab(roL, rdL, N_VERT0, PLATE_CORNER, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, N_VERT1, PLATE_CORNER, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, N_VERT2, PLATE_CORNER, t0, t1, n0)) return;

  // Precision 45-degree CNC top edge chamfers
  if (!clipSlab(roL, rdL, (N_SIDE0 + vec3(0.0, 1.0, 0.0)) * INV_SQ2, bevSide, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, (N_SIDE1 + vec3(0.0, 1.0, 0.0)) * INV_SQ2, bevSide, t0, t1, n0)) return;
  if (!clipSlab(roL, rdL, (N_SIDE2 + vec3(0.0, 1.0, 0.0)) * INV_SQ2, bevSide, t0, t1, n0)) return;

  if (t0 <= t1 && t0 > 1e-4 && t0 < best.t) {
    best.t = t0;
    best.localP = roL + t0 * rdL;
    if (toWorldRot) {
      best.n = normalize(n0.x * uTopAxX + n0.y * uTopAxY + n0.z * uTopAxZ);
    } else {
      best.n = n0;
    }
    best.mat = matId;
    best.axis = vec3(1.0, 0.0, 0.0);
    best.axialU = best.localP.x;
  }
}

// Ultra-fast direct analytical capped cylinder (zero clipSlab subcalls for instant SwiftShader LLVM JIT!)
void hitCappedRod(vec3 ro, vec3 rd, vec3 A, vec3 B, float R, int matId, inout Hit best) {
  vec3 AB = B - A;
  float L = length(AB);
  if (L < 1e-5) return;
  vec3 U = AB / L;
  vec3 oc = ro - A;
  float rdU = dot(rd, U);
  float ocU = dot(oc, U);
  vec3 rdp = rd - rdU * U;
  vec3 ocp = oc - ocU * U;
  float a = dot(rdp, rdp);
  float b = dot(ocp, rdp);
  float c = dot(ocp, ocp) - R * R;

  if (a > 1e-7) {
    float disc = b * b - a * c;
    if (disc < 0.0) return;
    float tSide = (-b - sqrt(disc)) / a;
    if (tSide > 1e-4 && tSide < best.t) {
      float s = ocU + tSide * rdU;
      if (s >= 0.0 && s <= L) {
        vec3 hp = oc + tSide * rd;
        best.t = tSide;
        best.n = normalize(hp - s * U);
        best.mat = matId;
        best.axis = U;
        best.axialU = s;
        best.localP = A + hp;
      }
    }
  }
  if (abs(rdU) > 1e-6) {
    float tCap = (rdU > 0.0 ? -ocU : (L - ocU)) / rdU;
    if (tCap > 1e-4 && tCap < best.t) {
      vec3 hp = oc + tCap * rd;
      float sCap = rdU > 0.0 ? 0.0 : L;
      vec3 radVec = hp - sCap * U;
      if (dot(radVec, radVec) <= R * R) {
        best.t = tCap;
        best.n = rdU > 0.0 ? -U : U;
        best.mat = matId;
        best.axis = U;
        best.axialU = sCap;
        best.localP = A + hp;
      }
    }
  }
}

void hitElbowSphere(vec3 ro, vec3 rd, vec3 C, float R, int matId, vec3 axisHint, inout Hit best) {
  vec3 oc = ro - C;
  float b = dot(oc, rd);
  float c = dot(oc, oc) - R * R;
  float disc = b * b - c;
  if (disc < 0.0) return;
  float t = -b - sqrt(disc);
  if (t > 1e-4 && t < best.t) {
    vec3 hp = ro + t * rd;
    best.t = t;
    best.n = normalize(hp - C);
    best.mat = matId;
    best.axis = axisHint;
    best.axialU = dot(hp, axisHint);
    best.localP = hp;
  }
}

void hitCableSeg(vec3 ro, vec3 rd, vec3 A, vec3 B, float baseR, inout Hit best) {
  // Sub-pixel anti-aliased minimum world radius so thin steel wires stay crisp at all resolutions
  float approxDist = length(0.5 * (A + B) - ro);
  float minPixelR = (0.85 * approxDist) / max(240.0, uFocal * uRes.y);
  float rad = max(baseR, minPixelR);
  hitCappedRod(ro, rd, A, B, rad, MAT_CABLE, best);
}

void traceCablePair(vec3 ro, vec3 rd, vec3 A, vec3 M, vec3 B, float rad, inout Hit best) {
  hitCableSeg(ro, rd, A, M, rad, best);
  hitCableSeg(ro, rd, M, B, rad, best);
  // Machined brass crimp ferrules / eyebolts at both cable anchor terminals!
  vec3 dirA = normalize(M - A + vec3(0.0, 1e-5, 0.0));
  vec3 dirB = normalize(M - B + vec3(0.0, 1e-5, 0.0));
  hitCappedRod(ro, rd, A - dirA * 0.008, A + dirA * 0.036, 0.0175, MAT_FERRULE, best);
  hitCappedRod(ro, rd, B - dirB * 0.008, B + dirB * 0.036, 0.0175, MAT_FERRULE, best);
}

void traceScene(vec3 ro, vec3 rd, inout Hit best) {
  if (rd.y < -1e-5) {
    float tDesk = (DESK_Y - ro.y) / rd.y;
    if (tDesk > 1e-4 && tDesk < 28.0) {
      best.t = tDesk;
      best.n = vec3(0.0, 1.0, 0.0);
      best.mat = MAT_DESK;
      best.axis = vec3(1.0, 0.0, 0.0);
      best.axialU = 0.0;
      best.localP = ro + tDesk * rd;
    }
  }

  // Tight bounding-sphere early-out around the entire tensegrity sculpture (skips 75% of background pixels!)
  vec3 bOc = ro - vec3(0.0, -0.04, 0.0);
  float bB = dot(bOc, rd);
  float bC = dot(bOc, bOc) - 1.48 * 1.48;
  if (bB * bB - bC < 0.0) return;

  // 1) Lower grounded triangular plate
  hitLocalTriPlate(ro - vec3(0.0, BOT_PLATE_Y, 0.0), rd, MAT_PLATE_BOT, false, best);

  // 2) Upper 6-DOF floating triangular plate (transform ray into upper rigid-body frame!)
  vec3 relRo = ro - uTopPos;
  vec3 roTopL = vec3(dot(relRo, uTopAxX), dot(relRo, uTopAxY), dot(relRo, uTopAxZ));
  vec3 rdTopL = vec3(dot(rd, uTopAxX), dot(rd, uTopAxY), dot(rd, uTopAxZ));
  hitLocalTriPlate(roTopL, rdTopL, MAT_PLATE_TOP, true, best);

  // 3) Lower cantilevered brushed-metal C-mast & Upper inverted cantilever hook
  hitCappedRod(ro, rd, LOW_ROOT, LOW_KNEE, R_STRUT, MAT_STRUT, best);
  hitElbowSphere(ro, rd, LOW_KNEE, R_STRUT, MAT_STRUT, normalize(LOW_TIP - LOW_ROOT), best);
  hitCappedRod(ro, rd, LOW_KNEE, LOW_TIP, R_STRUT * 0.94, MAT_STRUT, best);
  hitElbowSphere(ro, rd, LOW_TIP, R_STRUT * 0.94, MAT_STRUT, normalize(LOW_TIP - LOW_KNEE), best);

  hitCappedRod(ro, rd, uUpRoot, uUpKnee, R_STRUT, MAT_STRUT, best);
  hitElbowSphere(ro, rd, uUpKnee, R_STRUT, MAT_STRUT, normalize(uUpTip - uUpRoot), best);
  hitCappedRod(ro, rd, uUpKnee, uUpTip, R_STRUT * 0.94, MAT_STRUT, best);
  hitElbowSphere(ro, rd, uUpTip, R_STRUT * 0.94, MAT_STRUT, normalize(uUpTip - uUpKnee), best);

  // 4) Single compact loop for all 4 braided steel cables + 8 brass ferrules (small LLVM IR!)
  for (int i = 0; i < 4; i++) {
    float baseR = i == 0 ? 0.0110 : 0.0088;
    traceCablePair(ro, rd, uCableA[i], uCableMid[i], uCableB[i], baseR, best);
  }
}

float segDist2D(vec2 p, vec2 a, vec2 b, out float hOut) {
  vec2 pa = p - a;
  vec2 ba = b - a;
  float denom = max(dot(ba, ba), 1e-6);
  hOut = clamp(dot(pa, ba) / denom, 0.0, 1.0);
  return length(pa - ba * hOut);
}

float tubePlaneShadow(vec2 pXZ, float planeY, vec3 A, vec3 B, float rad, vec3 L, float strength) {
  if (max(A.y, B.y) <= planeY + 0.001) return 0.0;
  vec3 cA = A.y < planeY ? mix(B, A, (B.y - planeY) / max(B.y - A.y, 1e-4)) : A;
  vec3 cB = B.y < planeY ? mix(A, B, (A.y - planeY) / max(A.y - B.y, 1e-4)) : B;
  vec2 pA = cA.xz - ((cA.y - planeY) / L.y) * L.xz;
  vec2 pB = cB.xz - ((cB.y - planeY) / L.y) * L.xz;
  float h = 0.0;
  float d = segDist2D(pXZ, pA, pB, h);
  float elev = max(0.0, mix(cA.y, cB.y, h) - planeY);
  float penumbra = rad * 1.2 + elev * 0.105;
  float atten = 1.0 / (1.0 + elev * 0.52);
  return (1.0 - smoothstep(rad * 0.35, penumbra, d)) * strength * atten;
}

float triPlate2D(vec2 xz) {
  float d0 = dot(xz, N_SIDE0.xz) - PLATE_APOTHEM;
  float d1 = dot(xz, N_SIDE1.xz) - PLATE_APOTHEM;
  float d2 = dot(xz, N_SIDE2.xz) - PLATE_APOTHEM;
  float v0 = dot(xz, N_VERT0.xz) - PLATE_CORNER;
  float v1 = dot(xz, N_VERT1.xz) - PLATE_CORNER;
  float v2 = dot(xz, N_VERT2.xz) - PLATE_CORNER;
  return max(max(max(d0, d1), d2), max(max(v0, v1), v2));
}

vec3 studioMetalEnv(vec3 r) {
  float keyBox = smoothstep(0.46, 0.92, dot(r, normalize(vec3(-0.38, 0.76, 0.52))));
  float topStrip = smoothstep(0.36, 0.88, dot(r, normalize(vec3(0.16, 0.92, 0.35))));
  float fillRight = smoothstep(0.50, 0.93, dot(r, normalize(vec3(0.78, 0.30, 0.55))));
  vec3 softbox =
    vec3(1.00, 0.995, 0.985) * keyBox * 0.82 +
    vec3(0.97, 0.985, 1.00) * topStrip * 0.46 +
    vec3(0.94, 0.96, 1.00) * fillRight * 0.28;

  if (uHasBg == 1) {
    float rx = dot(r, uCamRight);
    float ry = dot(r, uCamUp);
    vec2 ruv = clamp(vec2(0.5 + 0.44 * rx, 0.5 + 0.44 * ry), 0.02, 0.98);
    vec2 envUv = clamp(ruv * uBgUv.xy + uBgUv.zw, 0.002, 0.998);
    vec3 photoSrgb = mix(texture(uBgSharp, envUv).rgb, texture(uBgBlur, envUv).rgb, 0.76);
    vec3 photoLin = pow(max(photoSrgb, vec3(0.0)), vec3(2.2)) * 1.36;
    return photoLin + softbox * 0.42;
  }

  float skyGrad = mix(0.18, 0.65, clamp(r.y * 0.5 + 0.5, 0.0, 1.0));
  float frontBounce = smoothstep(0.15, 0.80, r.z) * 0.16;
  return vec3(skyGrad + frontBounce) * vec3(0.96, 0.975, 1.0) + softbox;
}

vec3 galleryBackdrop(vec3 ro, vec3 rd) {
  float upT = clamp(rd.y * 1.6 + 0.38, 0.0, 1.0);
  vec3 wallTop = vec3(0.925, 0.916, 0.896);
  vec3 wallMid = vec3(0.948, 0.940, 0.922);
  vec3 col = mix(wallMid, wallTop, smoothstep(0.25, 0.95, upT));
  float vig = length(vec2(rd.x * 0.72, rd.y - 0.04));
  col *= 1.0 - smoothstep(0.18, 0.95, vig) * 0.085;
  return col;
}

vec3 toneMap(vec3 c) {
  c = max(c, vec3(0.0));
  vec3 x = c * 1.03;
  vec3 mapped = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14);
  return pow(clamp(mapped, 0.0, 1.0), vec3(1.0 / 2.2));
}

vec3 shadePlate(Hit h, vec3 p, vec3 rd) {
  vec3 n = h.n;
  vec3 V = -rd;
  float ndv = clamp(dot(n, V), 0.0, 1.0);
  vec3 L1 = normalize(vec3(-0.34, 0.82, 0.46));
  vec3 H1 = normalize(L1 + V);
  float diff = max(dot(n, L1), 0.0);
  float fresnel = 0.03 + 0.15 * pow(1.0 - ndv, 4.0);
  vec3 reflEnv = studioMetalEnv(reflect(rd, n));

  if (uFinish == 1) {
    // Rich American Dark Walnut wood grain
    vec3 lp = h.localP;
    float ring = sin(lp.x * 26.0 + sin(lp.z * 9.0) * 1.6) * 0.5 + 0.5;
    float fine = sin(lp.x * 135.0 + lp.z * 18.0) * 0.5 + 0.5;
    vec3 walnutDark = vec3(0.045, 0.022, 0.011);
    vec3 walnutWarm = vec3(0.125, 0.064, 0.028);
    vec3 wood = mix(walnutDark, walnutWarm, ring * 0.72 + fine * 0.28);
    float spec = pow(max(dot(n, H1), 0.0), 34.0) * 0.14;
    return wood * (0.42 + 0.78 * diff) + reflEnv * fresnel * 0.26 + vec3(1.0, 0.94, 0.84) * spec;
  }

  // Finish 0: Matte-satin obsidian black; Finish 2: Space-grey anodized titanium
  vec3 baseCol = uFinish == 2
    ? mix(vec3(0.065, 0.070, 0.078), vec3(0.095, 0.102, 0.114), clamp(n.y * 0.5 + 0.5, 0.0, 1.0))
    : mix(vec3(0.010, 0.011, 0.013), vec3(0.022, 0.023, 0.026), clamp(n.y * 0.5 + 0.5, 0.0, 1.0));
  float spec = pow(max(dot(n, H1), 0.0), 42.0) * (uFinish == 2 ? 0.22 : 0.14);
  return baseCol * (0.46 + 0.72 * diff) + reflEnv * fresnel * (uFinish == 2 ? 0.36 : 0.22) + vec3(spec);
}

vec3 shadeStrutOrCable(Hit h, vec3 p, vec3 rd) {
  vec3 n = h.n;
  vec3 V = -rd;
  float ndv = clamp(dot(n, V), 0.0, 1.0);
  vec3 L1 = normalize(vec3(-0.42, 0.76, 0.50));
  vec3 L2 = normalize(vec3(0.58, 0.36, 0.73));
  float diff1 = max(dot(n, L1), 0.0);
  float diff2 = max(dot(n, L2), 0.0);

  vec3 T = normalize(h.axis - dot(h.axis, n) * n + vec3(1e-5));
  vec3 r0 = reflect(rd, n);
  vec3 env = (
    studioMetalEnv(r0) * 0.5 +
    studioMetalEnv(normalize(r0 + T * 0.15)) * 0.25 +
    studioMetalEnv(normalize(r0 - T * 0.15)) * 0.25
  );

  vec3 H1 = normalize(L1 + V);
  float th1 = dot(T, H1);
  float nh1 = max(dot(n, H1), 0.0);

  if (h.mat == MAT_FERRULE || (h.mat == MAT_STRUT && uFinish == 1)) {
    // Turned warm brushed brass
    float grain = sin(h.axialU * 380.0) * 0.02;
    vec3 brass = vec3(0.72, 0.52, 0.20) + grain;
    float spec = pow(nh1, 26.0) * exp(-th1 * th1 * 2.8) * 0.75;
    return (brass * (0.24 + 0.52 * diff1 + 0.20 * diff2) * 0.55 + brass * env * 0.74 + vec3(1.0, 0.90, 0.65) * spec) * mix(0.28, 1.06, pow(ndv, 0.70));
  }

  if (h.mat == MAT_CABLE) {
    // High-tensile braided stainless-steel wire with helical strand specular glints!
    float braid = sin(h.axialU * 520.0 + atan(n.z, n.x) * 3.0) * 0.09;
    vec3 steel = vec3(0.64, 0.67, 0.72) + braid;
    float wireSpec = pow(nh1, 18.0) * 0.95;
    return steel * (0.26 + 0.52 * diff1 + 0.24 * diff2) * 0.52 + env * 0.58 + vec3(1.0, 0.99, 0.97) * wireSpec;
  }

  // Brushed 6061-T6 silver aluminium (Finish 0) or champagne titanium (Finish 2)
  float brush = sin(h.axialU * 320.0 + dot(p, vec3(31.0, 47.0, 19.0))) * 0.015;
  vec3 albedo = (uFinish == 2 ? vec3(0.62, 0.60, 0.57) : vec3(0.75, 0.765, 0.79)) + brush;
  float anisoSpec = pow(nh1, 22.0) * exp(-th1 * th1 * 3.2) * 0.66;
  float edgeRim = mix(0.22, 1.06, pow(ndv, 0.74));
  return (albedo * (0.24 + 0.48 * diff1 + 0.18 * diff2) * 0.48 + env * 0.56) * edgeRim + vec3(anisoSpec);
}

vec3 renderRaySrgb(vec3 ro, vec3 rd, vec2 screenUV) {
  Hit best;
  best.t = 1e9;
  best.n = vec3(0.0, 1.0, 0.0);
  best.mat = MAT_NONE;
  best.axis = vec3(0.0, 1.0, 0.0);
  best.axialU = 0.0;
  best.localP = vec3(0.0);

  traceScene(ro, rd, best);

  if (best.mat == MAT_NONE) {
    if (uHasBg == 1) return sampleRealBg(screenUV, 0.0);
    return toneMap(galleryBackdrop(ro, rd));
  }

  vec3 p = ro + best.t * rd;

  if (best.mat == MAT_DESK) {
    float distFade = smoothstep(2.4, 8.6, length(p.xz));
    vec3 L = normalize(vec3(-0.26, 1.0, 0.32));

    // Analytical lower base plate softbox shadow + floating upper plate & strut/cable penumbra shadows!
    float dBot = triPlate2D(p.xz - vec2(0.02, -0.025));
    float shBotTight = (1.0 - smoothstep(-0.015, 0.055, dBot)) * 0.62;
    float shBotSoft = (1.0 - smoothstep(-0.06, 0.28, dBot)) * 0.24;

    vec2 topProjOff = uTopPos.xz - ((uTopPos.y - DESK_Y) / L.y) * L.xz;
    float dTop = triPlate2D(p.xz - topProjOff);
    float shTopFloat = (1.0 - smoothstep(-0.10, 0.38, dTop)) * 0.18;

    float shStruts = 0.0;
    shStruts += tubePlaneShadow(p.xz, DESK_Y, LOW_ROOT, LOW_KNEE, R_STRUT, L, 0.22);
    shStruts += tubePlaneShadow(p.xz, DESK_Y, LOW_KNEE, LOW_TIP, R_STRUT, L, 0.20);
    shStruts += tubePlaneShadow(p.xz, DESK_Y, uUpRoot, uUpKnee, R_STRUT, L, 0.18);
    shStruts += tubePlaneShadow(p.xz, DESK_Y, uUpKnee, uUpTip, R_STRUT, L, 0.16);
    shStruts += tubePlaneShadow(p.xz, DESK_Y, uCableA[1], uCableB[1], 0.012, L, 0.09);
    shStruts += tubePlaneShadow(p.xz, DESK_Y, uCableA[2], uCableB[2], 0.012, L, 0.09);

    float rawOcc = clamp(1.0 - shBotTight - shBotSoft - shTopFloat - shStruts * 0.65, 0.16, 1.0);

    if (uHasBg == 1) {
      float occ = mix(rawOcc, 1.0, distFade);
      return sampleRealBg(screenUV, 0.0) * mix(1.0, occ, 0.94);
    }

    vec3 bg = galleryBackdrop(ro, rd);
    vec3 deskCol = vec3(0.922, 0.912, 0.892);
    float spot = 1.0 - smoothstep(0.4, 3.6, length(p.xz * vec2(0.8, 1.05))) * 0.075;
    deskCol *= spot * rawOcc;
    return toneMap(mix(deskCol, bg, distFade));
  }

  vec3 linCol = (best.mat == MAT_PLATE_BOT || best.mat == MAT_PLATE_TOP)
    ? shadePlate(best, p, rd)
    : shadeStrutOrCable(best, p, rd);

  return toneMap(linCol);
}

void main() {
  float objScale = max(0.25, uObjTrans.z);
  const vec2 OFFS[4] = vec2[4](
    vec2(-0.375, -0.125),
    vec2( 0.125, -0.375),
    vec2( 0.375,  0.125),
    vec2(-0.125,  0.375)
  );
  int samples = uAA > 1.5 ? 4 : 1;
  vec3 sum = vec3(0.0);
  for (int i = 0; i < 4; i++) {
    if (i >= samples) break;
    vec2 fragPt = samples > 1 ? (gl_FragCoord.xy + OFFS[i]) : gl_FragCoord.xy;
    vec2 objFrag = (fragPt - (vec2(0.5) + uObjTrans.xy) * uRes) / objScale + 0.5 * uRes;
    vec2 uv = (objFrag - 0.5 * uRes) / uRes.y;
    vec3 rd = normalize(uv.x * uCamRight + uv.y * uCamUp + uFocal * uCamFwd);
    sum += renderRaySrgb(uCamPos, rd, fragPt / uRes);
  }
  sum /= float(samples);
  float dither = (hash12(gl_FragCoord.xy) - hash12(gl_FragCoord.xy + vec2(17.3, 29.7))) / 255.0;
  fragColor = vec4(clamp(sum + dither, 0.0, 1.0), 1.0);
}`;

  let gl = null;
  let glProg = null;
  let glVao = null;
  let glUniforms = null;
  let isSoftwareGL = false;
  let ctx2d = null;
  let cssWidth = 1;
  let cssHeight = 1;
  let pixelDpr = 1;

  const bufCableA = new Float32Array(12);
  const bufCableMid = new Float32Array(12);
  const bufCableB = new Float32Array(12);

  function compileShader(context, type, src) {
    const sh = context.createShader(type);
    context.shaderSource(sh, src);
    context.compileShader(sh);
    if (!context.getShaderParameter(sh, context.COMPILE_STATUS)) {
      context.deleteShader(sh);
      return null;
    }
    return sh;
  }

  function initWebGL() {
    if (!stage) return false;
    let probe = null;
    try {
      const testCanvas = document.createElement('canvas');
      probe = testCanvas.getContext('webgl2');
      if (!probe) return false;
      const tvs = compileShader(probe, probe.VERTEX_SHADER, VERT_SRC);
      const tfs = compileShader(probe, probe.FRAGMENT_SHADER, FRAG_SRC);
      if (!tvs || !tfs) return false;
      const tprog = probe.createProgram();
      probe.attachShader(tprog, tvs);
      probe.attachShader(tprog, tfs);
      probe.linkProgram(tprog);
      const ok = Boolean(probe.getProgramParameter(tprog, probe.LINK_STATUS));
      probe.deleteProgram(tprog);
      probe.deleteShader(tvs);
      probe.deleteShader(tfs);
      const loseExt = probe.getExtension('WEBGL_lose_context');
      if (loseExt) loseExt.loseContext();
      if (!ok) return false;
    } catch {
      return false;
    }

    let context = null;
    try {
      context = stage.getContext('webgl2', {
        alpha: false,
        antialias: false,
        depth: false,
        stencil: false,
        powerPreference: 'high-performance',
        preserveDrawingBuffer: true
      });
    } catch {
      context = null;
    }
    if (!context) return false;

    const vs = compileShader(context, context.VERTEX_SHADER, VERT_SRC);
    const fs = compileShader(context, context.FRAGMENT_SHADER, FRAG_SRC);
    if (!vs || !fs) return false;

    const prog = context.createProgram();
    context.attachShader(prog, vs);
    context.attachShader(prog, fs);
    context.linkProgram(prog);
    context.deleteShader(vs);
    context.deleteShader(fs);
    if (!context.getProgramParameter(prog, context.LINK_STATUS)) {
      context.deleteProgram(prog);
      return false;
    }

    const vao = context.createVertexArray();
    try {
      const dbg = context.getExtension('WEBGL_debug_renderer_info');
      const rendererStr = String(
        (dbg && context.getParameter(dbg.UNMASKED_RENDERER_WEBGL)) ||
        context.getParameter(context.RENDERER) || ''
      );
      isSoftwareGL = /swiftshader|llvmpipe|software|basic render|warp/i.test(rendererStr) || Boolean(navigator.webdriver);
    } catch {
      isSoftwareGL = false;
    }

    gl = context;
    glProg = prog;
    glVao = vao;
    glUniforms = {
      uRes: context.getUniformLocation(prog, 'uRes'),
      uCamPos: context.getUniformLocation(prog, 'uCamPos'),
      uCamFwd: context.getUniformLocation(prog, 'uCamFwd'),
      uCamRight: context.getUniformLocation(prog, 'uCamRight'),
      uCamUp: context.getUniformLocation(prog, 'uCamUp'),
      uFocal: context.getUniformLocation(prog, 'uFocal'),
      uFinish: context.getUniformLocation(prog, 'uFinish'),
      uTopPos: context.getUniformLocation(prog, 'uTopPos'),
      uTopAxX: context.getUniformLocation(prog, 'uTopAxX'),
      uTopAxY: context.getUniformLocation(prog, 'uTopAxY'),
      uTopAxZ: context.getUniformLocation(prog, 'uTopAxZ'),
      uUpRoot: context.getUniformLocation(prog, 'uUpRoot'),
      uUpKnee: context.getUniformLocation(prog, 'uUpKnee'),
      uUpTip: context.getUniformLocation(prog, 'uUpTip'),
      uCableA: context.getUniformLocation(prog, 'uCableA[0]'),
      uCableMid: context.getUniformLocation(prog, 'uCableMid[0]'),
      uCableB: context.getUniformLocation(prog, 'uCableB[0]'),
      uAA: context.getUniformLocation(prog, 'uAA'),
      uHasBg: context.getUniformLocation(prog, 'uHasBg'),
      uBgSharp: context.getUniformLocation(prog, 'uBgSharp'),
      uBgBlur: context.getUniformLocation(prog, 'uBgBlur'),
      uBgBlurAmt: context.getUniformLocation(prog, 'uBgBlurAmt'),
      uBgUv: context.getUniformLocation(prog, 'uBgUv'),
      uObjTrans: context.getUniformLocation(prog, 'uObjTrans'),
      uEnvAvg: context.getUniformLocation(prog, 'uEnvAvg'),
      uEnvTop: context.getUniformLocation(prog, 'uEnvTop'),
      uEnvBot: context.getUniformLocation(prog, 'uEnvBot')
    };
    return true;
  }

  function initRenderer() {
    if (initWebGL()) {
      ctx2d = null;
      return;
    }
    gl = null;
    try {
      ctx2d = stage.getContext('2d');
    } catch {
      ctx2d = null;
    }
  }

  function resizeStage() {
    if (!stage) return;
    const rect = stage.getBoundingClientRect();
    cssWidth = Math.max(1, Math.round(rect.width || window.innerWidth || 1));
    cssHeight = Math.max(1, Math.round(rect.height || window.innerHeight || 1));
    const rawDpr = isSoftwareGL ? 1 : Math.min(window.devicePixelRatio || 1, 2);
    const maxEdge = Math.max(cssWidth, cssHeight) * rawDpr;
    pixelDpr = maxEdge > 3840 ? (3840 / Math.max(cssWidth, cssHeight)) : rawDpr;
    const pw = Math.max(1, Math.round(cssWidth * pixelDpr));
    const ph = Math.max(1, Math.round(cssHeight * pixelDpr));
    if (stage.width !== pw || stage.height !== ph) {
      stage.width = pw;
      stage.height = ph;
    }
  }

  // High-craft Canvas 2D fallback (if WebGL 2 is unavailable)
  function render2DFallback(cam, kin) {
    if (!ctx2d) return;
    const c = ctx2d;
    const w = stage.width;
    const h = stage.height;
    c.save();
    const hasRealBg = Boolean(backdrop && backdrop.draw2DBackground(c, w, h, false));
    if (!hasRealBg) {
      const bgGrad = c.createRadialGradient(w * 0.48, h * 0.42, h * 0.05, w * 0.5, h * 0.5, Math.max(w, h) * 0.72);
      bgGrad.addColorStop(0, '#f1efe8');
      bgGrad.addColorStop(1, '#ddd9d0');
      c.fillStyle = bgGrad;
      c.fillRect(0, 0, w, h);
    } else {
      const pose = backdrop.getPose();
      c.translate(w * (0.5 + pose.objX), h * (0.5 + pose.objY));
      c.scale(pose.objScale, pose.objScale);
      c.translate(-w * 0.5, -h * 0.5);
    }

    const plateColor = sim.state.finishIndex === 1 ? '#3b2010' : (sim.state.finishIndex === 2 ? '#454952' : '#1b1d22');
    const strutColor = sim.state.finishIndex === 1 ? '#c89b42' : '#c8cdd4';

    // Lower plate triangle
    c.fillStyle = plateColor;
    c.beginPath();
    VERT_ANGLES.forEach((ang, idx) => {
      const pt = cam.project(Math.cos(ang) * 0.68, GEOM.botPlateCenterY, Math.sin(ang) * 0.68);
      if (idx === 0) c.moveTo(pt.x, pt.y);
      else c.lineTo(pt.x, pt.y);
    });
    c.closePath();
    c.fill();

    // 4 steel cables
    for (let i = 0; i < 4; i++) {
      const cb = kin.cables[i];
      const pA = cam.project(cb.a[0], cb.a[1], cb.a[2]);
      const pM = cam.project(cb.mid[0], cb.mid[1], cb.mid[2]);
      const pB = cam.project(cb.b[0], cb.b[1], cb.b[2]);
      c.strokeStyle = i === 0 ? '#3c424c' : '#585f6a';
      c.lineWidth = Math.max(1.5, (i === 0 ? 2.6 : 1.8) * pixelDpr);
      c.beginPath();
      c.moveTo(pA.x, pA.y);
      c.quadraticCurveTo(pM.x, pM.y, pB.x, pB.y);
      c.stroke();
    }

    // Lower & Upper cantilever brackets
    c.strokeStyle = strutColor;
    c.lineCap = 'round';
    c.lineJoin = 'round';
    c.lineWidth = Math.max(4, 11 * pixelDpr);
    for (const [r, k, tip] of [
      [kin.lowRoot, kin.lowKnee, kin.lowTip],
      [kin.upRoot, kin.upKnee, kin.upTip]
    ]) {
      const p1 = cam.project(r[0], r[1], r[2]);
      const p2 = cam.project(k[0], k[1], k[2]);
      const p3 = cam.project(tip[0], tip[1], tip[2]);
      c.beginPath();
      c.moveTo(p1.x, p1.y);
      c.lineTo(p2.x, p2.y);
      c.lineTo(p3.x, p3.y);
      c.stroke();
    }

    // Upper plate triangle
    c.fillStyle = plateColor;
    c.beginPath();
    for (let i = 1; i <= 3; i++) {
      const b = kin.cables[i].b;
      const pt = cam.project(b[0] * 1.18, b[1] + 0.04, b[2] * 1.18);
      if (i === 1) c.moveTo(pt.x, pt.y);
      else c.lineTo(pt.x, pt.y);
    }
    c.closePath();
    c.fill();
    c.restore();
  }

  function renderFrame() {
    if (!stage) return;
    const pw = stage.width;
    const ph = stage.height;
    const cam = getCamera(pw, ph);
    const kin = sim.computeKinematics();

    if (gl && glProg && !gl.isContextLost()) {
      for (let i = 0; i < 4; i++) {
        const cb = kin.cables[i];
        const o = i * 3;
        bufCableA[o] = cb.a[0]; bufCableA[o + 1] = cb.a[1]; bufCableA[o + 2] = cb.a[2];
        bufCableMid[o] = cb.mid[0]; bufCableMid[o + 1] = cb.mid[1]; bufCableMid[o + 2] = cb.mid[2];
        bufCableB[o] = cb.b[0]; bufCableB[o + 1] = cb.b[1]; bufCableB[o + 2] = cb.b[2];
      }

      gl.viewport(0, 0, pw, ph);
      gl.useProgram(glProg);
      gl.bindVertexArray(glVao);
      gl.uniform2f(glUniforms.uRes, pw, ph);
      gl.uniform3f(glUniforms.uCamPos, cam.ro[0], cam.ro[1], cam.ro[2]);
      gl.uniform3f(glUniforms.uCamFwd, cam.fw[0], cam.fw[1], cam.fw[2]);
      gl.uniform3f(glUniforms.uCamRight, cam.rt[0], cam.rt[1], cam.rt[2]);
      gl.uniform3f(glUniforms.uCamUp, cam.up[0], cam.up[1], cam.up[2]);
      gl.uniform1f(glUniforms.uFocal, cam.focal);
      gl.uniform1i(glUniforms.uFinish, sim.state.finishIndex);
      gl.uniform3f(glUniforms.uTopPos, kin.pos[0], kin.pos[1], kin.pos[2]);
      gl.uniform3f(glUniforms.uTopAxX, kin.localAxisX[0], kin.localAxisX[1], kin.localAxisX[2]);
      gl.uniform3f(glUniforms.uTopAxY, kin.localAxisY[0], kin.localAxisY[1], kin.localAxisY[2]);
      gl.uniform3f(glUniforms.uTopAxZ, kin.localAxisZ[0], kin.localAxisZ[1], kin.localAxisZ[2]);
      gl.uniform3f(glUniforms.uUpRoot, kin.upRoot[0], kin.upRoot[1], kin.upRoot[2]);
      gl.uniform3f(glUniforms.uUpKnee, kin.upKnee[0], kin.upKnee[1], kin.upKnee[2]);
      gl.uniform3f(glUniforms.uUpTip, kin.upTip[0], kin.upTip[1], kin.upTip[2]);
      gl.uniform3fv(glUniforms.uCableA, bufCableA);
      gl.uniform3fv(glUniforms.uCableMid, bufCableMid);
      gl.uniform3fv(glUniforms.uCableB, bufCableB);
      gl.uniform1f(glUniforms.uAA, (!isSoftwareGL && pixelDpr <= 1.35) ? 2.0 : 1.0);

      if (backdrop) {
        backdrop.bindWebGLTextures(gl, 0, 1);
        const bu = backdrop.getWebGLUniforms(cssWidth, cssHeight);
        gl.uniform1i(glUniforms.uHasBg, bu.active);
        gl.uniform1i(glUniforms.uBgSharp, 0);
        gl.uniform1i(glUniforms.uBgBlur, 1);
        gl.uniform1f(glUniforms.uBgBlurAmt, bu.blur);
        gl.uniform4fv(glUniforms.uBgUv, bu.uvTrans);
        gl.uniform4fv(glUniforms.uObjTrans, bu.objTrans);
        gl.uniform3fv(glUniforms.uEnvAvg, bu.envAvg);
        gl.uniform3fv(glUniforms.uEnvTop, bu.envTop);
        gl.uniform3fv(glUniforms.uEnvBot, bu.envBot);
      } else {
        gl.uniform1i(glUniforms.uHasBg, 0);
        gl.uniform4f(glUniforms.uObjTrans, 0, 0, 1, 0);
      }
      gl.drawArrays(gl.TRIANGLES, 0, 3);
      return;
    }
    render2DFallback(cam, kin);
  }

  if (stage) {
    stage.addEventListener('webglcontextlost', e => {
      e.preventDefault();
      stopLoop();
    });
    stage.addEventListener('webglcontextrestored', () => {
      initRenderer();
      resizeStage();
      renderFrame();
      if (!sim.state.atRest) ensureLoop();
    });
  }

  // =========================================================================
  // Animation Loop Lifecycle (Zero Idle/Background Battery Drain)
  // =========================================================================
  let rafId = 0;
  let lastFrameTs = 0;

  function stopLoop() {
    if (rafId) {
      cancelAnimationFrame(rafId);
      rafId = 0;
    }
    lastFrameTs = 0;
  }

  function tick(ts) {
    rafId = 0;
    if (document.hidden) {
      lastFrameTs = 0;
      return;
    }
    const dt = lastFrameTs > 0 ? Math.min((ts - lastFrameTs) / 1000, 0.04) : (1 / 60);
    lastFrameTs = ts;

    sim.step(dt);
    renderFrame();
    updateAudioFrame();

    if (sim.state.atRest && !sim.state.grabbed) {
      suspendAudio();
      lastFrameTs = 0;
      return;
    }
    rafId = requestAnimationFrame(tick);
  }

  function ensureLoop() {
    if (document.hidden) return;
    if (!rafId) {
      lastFrameTs = 0;
      rafId = requestAnimationFrame(tick);
    }
  }

  function requestFrame() {
    if (document.hidden) return;
    renderFrame();
    if (!sim.state.atRest || sim.state.grabbed) {
      ensureLoop();
    }
  }

  // =========================================================================
  // Immersive Top Bar (#chrome), Upper Table Press/Twist & Cable Pluck Swipe
  // =========================================================================
  let immersiveTimer = 0;
  let isImmersive = false;

  function setImmersive(hide) {
    isImmersive = Boolean(hide);
    if (chrome) chrome.classList.toggle('is-immersive', isImmersive);
  }

  function hideChrome() {
    clearTimeout(immersiveTimer);
    setImmersive(true);
  }

  function scheduleImmersive(delayMs = 3400) {
    clearTimeout(immersiveTimer);
    if (dialog && dialog.open) return;
    immersiveTimer = setTimeout(() => {
      if (dialog && dialog.open) return;
      if (document.activeElement === helpBtn) return;
      if (!sim.state.atRest) setImmersive(true);
    }, delayMs);
  }

  function wakeChrome() {
    setImmersive(false);
    scheduleImmersive(4200);
  }

  const backdrop = typeof createRealBackdrop === 'function' ? createRealBackdrop({
    slug: 'tensegrity-table',
    mode: 'webgl',
    anchor: 'desk',
    dialog,
    stageEl: stage,
    showToast,
    onChange: () => requestFrame(),
    onEnterFraming: () => hideChrome(),
    onExitFraming: () => scheduleImmersive(2600)
  }) : null;

  function ptSegDistCss(px, py, ax, ay, bx, by) {
    const vx = bx - ax;
    const vy = by - ay;
    const wx = px - ax;
    const wy = py - ay;
    const l2 = vx * vx + vy * vy || 1e-6;
    const s = clamp((wx * vx + wy * vy) / l2, 0, 1);
    return Math.hypot(wx - s * vx, wy - s * vy);
  }

  // Detect 2D segment crossing for guitar-string cable swipe plucking!
  function segmentsCross2D(ax, ay, bx, by, cx, cy, dx, dy) {
    const ccw = (p1x, p1y, p2x, p2y, p3x, p3y) => (p3y - p1y) * (p2x - p1x) > (p2y - p1y) * (p3x - p1x);
    return (ccw(ax, ay, cx, cy, dx, dy) !== ccw(bx, by, cx, cy, dx, dy)) &&
           (ccw(ax, ay, bx, by, cx, cy) !== ccw(ax, ay, bx, by, dx, dy));
  }

  let activePointerId = null;
  let pointerStartX = 0;
  let pointerStartY = 0;
  let lastPointerX = 0;
  let lastPointerY = 0;
  let pointerMoved = false;
  let grabInitialDelta = [0, 0, 0];
  let grabInitialRotY = 0;
  let grabInitialRotZ = 0;
  let pluckCooldown = [0, 0, 0, 0];

  function hitTestUpperTableOrCable(clientX, clientY, pointerType) {
    if (!stage) return { type: 'none' };
    const rect = stage.getBoundingClientRect();
    const [ox, oy] = backdrop ? backdrop.toObjectClient(clientX, clientY, rect) : [clientX, clientY];
    const px = ox - rect.left;
    const py = oy - rect.top;
    const objScale = backdrop && backdrop.isActive() ? Math.max(0.4, backdrop.getPose().objScale) : 1;
    const cam = getCamera(rect.width, rect.height);
    const kin = sim.computeKinematics();

    // 1) Check upper floating platform & upper inverted cantilever arm
    const topC = cam.project(kin.pos[0], kin.pos[1], kin.pos[2]);
    const plateRadPx = Math.max(70, 0.72 * topC.scale) / objScale;
    if (Math.abs(px - topC.x) <= plateRadPx && Math.abs(py - topC.y) <= plateRadPx * 0.55) {
      return { type: 'table', offsetXNorm: (px - topC.x) / plateRadPx };
    }
    const uR = cam.project(kin.upRoot[0], kin.upRoot[1], kin.upRoot[2]);
    const uK = cam.project(kin.upKnee[0], kin.upKnee[1], kin.upKnee[2]);
    const uT = cam.project(kin.upTip[0], kin.upTip[1], kin.upTip[2]);
    const strutThresh = (pointerType === 'touch' ? 40 : 28) / objScale;
    if (
      ptSegDistCss(px, py, uR.x, uR.y, uK.x, uK.y) <= strutThresh ||
      ptSegDistCss(px, py, uK.x, uK.y, uT.x, uT.y) <= strutThresh
    ) {
      return { type: 'table', offsetXNorm: 0.45 };
    }

    // 2) Direct tap/press on any of the 4 steel tension cables
    const wireThresh = (pointerType === 'touch' ? 34 : 22) / objScale;
    for (let i = 0; i < 4; i++) {
      const cb = kin.cables[i];
      const cA = cam.project(cb.a[0], cb.a[1], cb.a[2]);
      const cB = cam.project(cb.b[0], cb.b[1], cb.b[2]);
      if (ptSegDistCss(px, py, cA.x, cA.y, cB.x, cB.y) <= wireThresh) {
        return { type: 'cable', index: i };
      }
    }
    return { type: 'none' };
  }

  let grabOffsetXNorm = 0;

  if (stage) {
    stage.addEventListener('pointerdown', e => {
      if (backdrop && backdrop.isFraming()) return;
      if (e.button !== undefined && e.button !== 0) return;
      if (activePointerId !== null) return;
      if (!userHasInteracted) userHasInteracted = true;

      activePointerId = e.pointerId;
      pointerStartX = e.clientX;
      pointerStartY = e.clientY;
      lastPointerX = e.clientX;
      lastPointerY = e.clientY;
      pointerMoved = false;

      const hit = hitTestUpperTableOrCable(e.clientX, e.clientY, e.pointerType);
      if (hit.type === 'table') {
        grabOffsetXNorm = hit.offsetXNorm || 0;
        grabInitialDelta = [sim.state.pos[0], sim.state.pos[1] - GEOM.topEqY, sim.state.pos[2]];
        grabInitialRotY = sim.state.rot[1];
        grabInitialRotZ = sim.state.rot[2];
        sim.beginTableGrab();
        ensureAudio();
        stage.classList.add('is-dragging');
        try { stage.setPointerCapture(e.pointerId); } catch {}
        setImmersive(true);
        ensureLoop();
      } else if (hit.type === 'cable') {
        sim.pluckCable(hit.index, 0.85);
        pluckCooldown[hit.index] = performance.now();
        ensureAudio();
        try { stage.setPointerCapture(e.pointerId); } catch {}
        setImmersive(true);
        ensureLoop();
      } else {
        try { stage.setPointerCapture(e.pointerId); } catch {}
      }
    });

    stage.addEventListener('pointermove', e => {
      if (backdrop && backdrop.isFraming()) return;
      if (e.pointerType === 'mouse' && activePointerId === null && e.clientY < 68) {
        wakeChrome();
      }
      if (e.pointerId !== activePointerId) return;
      const dist = Math.hypot(e.clientX - pointerStartX, e.clientY - pointerStartY);
      if (dist > 6) pointerMoved = true;

      const span = Math.max(260, Math.min(cssWidth, cssHeight));
      if (sim.state.grabbed) {
        const dxNorm = (e.clientX - pointerStartX) / span;
        const dyNorm = (e.clientY - pointerStartY) / span;
        // Pushing down lowers Y (slackening outer cables!), dragging horizontally shifts X & twists yaw!
        const dxWorld = grabInitialDelta[0] + dxNorm * 0.24;
        const dyWorld = grabInitialDelta[1] - dyNorm * 0.26;
        const yawTwist = grabInitialRotY + dxNorm * 0.75;
        const tiltZ = grabInitialRotZ - dyNorm * grabOffsetXNorm * 0.45 - dxNorm * 0.22;
        sim.updateTableGrab(dxWorld, dyWorld, yawTwist, tiltZ);
        ensureLoop();
      } else if (pointerMoved) {
        // Check if swipe crossed any of the 4 tensioned steel cables like strumming strings!
        const rect = stage.getBoundingClientRect();
        const [ox0, oy0] = backdrop ? backdrop.toObjectClient(lastPointerX, lastPointerY, rect) : [lastPointerX, lastPointerY];
        const [ox1, oy1] = backdrop ? backdrop.toObjectClient(e.clientX, e.clientY, rect) : [e.clientX, e.clientY];
        const cam = getCamera(rect.width, rect.height);
        const kin = sim.computeKinematics();
        const now = performance.now();
        const swipeSpeed = clamp(Math.hypot(e.clientX - lastPointerX, e.clientY - lastPointerY) / 28, 0.35, 1.1);

        for (let i = 0; i < 4; i++) {
          if (now - pluckCooldown[i] < 130) continue;
          const cb = kin.cables[i];
          const cA = cam.project(cb.a[0], cb.a[1], cb.a[2]);
          const cB = cam.project(cb.b[0], cb.b[1], cb.b[2]);
          if (segmentsCross2D(
            ox0 - rect.left, oy0 - rect.top,
            ox1 - rect.left, oy1 - rect.top,
            cA.x, cA.y, cB.x, cB.y
          )) {
            pluckCooldown[i] = now;
            sim.pluckCable(i, swipeSpeed);
            ensureAudio();
            ensureLoop();
          }
        }
      }

      lastPointerX = e.clientX;
      lastPointerY = e.clientY;
    });

    const finishPointer = e => {
      if (e.pointerId !== activePointerId) return;
      try {
        if (stage.hasPointerCapture(e.pointerId)) stage.releasePointerCapture(e.pointerId);
      } catch {}
      activePointerId = null;
      stage.classList.remove('is-dragging');

      if (sim.state.grabbed) {
        sim.endTableGrab();
        ensureAudio();
        ensureLoop();
        scheduleImmersive(2600);
      } else if (!pointerMoved && sim.state.atRest) {
        if (isImmersive) wakeChrome();
        else setImmersive(true);
      } else if (!pointerMoved) {
        if (isImmersive) wakeChrome();
        else setImmersive(true);
      }
    };

    stage.addEventListener('pointerup', finishPointer);
    stage.addEventListener('pointercancel', finishPointer);
  }

  // =========================================================================
  // Dialog Controls, Blur Guard, Fullscreen, Share & Keyboard Shortcuts
  // =========================================================================
  if (helpBtn && dialog) {
    helpBtn.addEventListener('pointerdown', () => {
      helpBtn.dataset.pointerOpen = '1';
    });
    helpBtn.onclick = () => {
      clearTimeout(immersiveTimer);
      setImmersive(false);
      dialog.showModal();
      if (helpBtn.dataset.pointerOpen === '1') {
        delete helpBtn.dataset.pointerOpen;
        helpBtn.blur();
      }
    };
    dialog.addEventListener('close', () => {
      if (document.activeElement === helpBtn) helpBtn.blur();
      scheduleImmersive(3800);
      requestFrame();
    });
    dialog.addEventListener('click', e => {
      if (e.target === dialog) dialog.close();
    });
  }
  if (closeBtn && dialog) {
    closeBtn.onclick = e => {
      e.preventDefault();
      dialog.close();
    };
  }

  if (pluckBtn) {
    pluckBtn.onclick = () => {
      if (!userHasInteracted) userHasInteracted = true;
      sim.pressAndRebound();
      if (dialog && dialog.open) dialog.close();
      hideChrome();
      ensureAudio();
      ensureLoop();
    };
  }

  if (finishBtn) {
    finishBtn.onclick = () => {
      if (!userHasInteracted) userHasInteracted = true;
      sim.setFinishIndex(sim.state.finishIndex + 1);
      try { localStorage.setItem(finishPrefKey, String(sim.state.finishIndex)); } catch {}
      syncToggleLabels();
      renderFrame();
      showToast(currentMessages()[sim.getFinish().toastKey]);
    };
  }

  if (calmBtn) {
    calmBtn.onclick = () => {
      sim.settleEquilibrium();
      stopLoop();
      renderFrame();
      suspendAudio();
      if (dialog && dialog.open) dialog.close();
      hideChrome();
      showToast(currentMessages().settledToast);
    };
  }

  if (soundBtn) {
    soundBtn.onclick = () => {
      soundEnabled = !soundEnabled;
      try { localStorage.setItem(soundPrefKey, soundEnabled ? '1' : '0'); } catch {}
      syncToggleLabels();
      if (soundEnabled) {
        if (!userHasInteracted) userHasInteracted = true;
        ensureAudio();
      } else {
        suspendAudio();
      }
    };
  }

  const docEl = document.documentElement;
  const canFullscreen = Boolean(
    (docEl && typeof docEl.requestFullscreen === 'function' && document.fullscreenEnabled !== false) ||
    (docEl && typeof docEl.webkitRequestFullscreen === 'function')
  );
  if (fullscreenBtn) {
    fullscreenBtn.toggleAttribute('hidden', !canFullscreen);
    if (canFullscreen) {
      fullscreenBtn.onclick = async () => {
        try {
          const active = document.fullscreenElement || document.webkitFullscreenElement;
          if (active) {
            if (typeof document.exitFullscreen === 'function') await document.exitFullscreen();
            else if (typeof document.webkitExitFullscreen === 'function') document.webkitExitFullscreen();
          } else if (typeof docEl.requestFullscreen === 'function') {
            await docEl.requestFullscreen();
          } else if (typeof docEl.webkitRequestFullscreen === 'function') {
            docEl.webkitRequestFullscreen();
          }
        } catch {}
        syncToggleLabels();
      };
      document.addEventListener('fullscreenchange', syncToggleLabels);
      document.addEventListener('webkitfullscreenchange', syncToggleLabels);
    }
  }

  if (shareBtn) {
    shareBtn.onclick = async () => {
      const msg = currentMessages();
      const url = /^https?:$/.test(location.protocol) ? location.origin + location.pathname : '';
      const title = document.title;
      const summary = url ? `${title} — ${url}` : title;
      if (typeof navigator.share === 'function') {
        try {
          await navigator.share(url ? { title, text: title, url } : { title, text: title });
          return;
        } catch (err) {
          if (err && err.name === 'AbortError') return;
        }
      }
      if (navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
        try {
          await navigator.clipboard.writeText(summary);
          showToast(msg.shareCopied);
          return;
        } catch {}
      }
      try {
        const area = document.createElement('textarea');
        area.value = summary;
        area.setAttribute('readonly', '');
        area.style.position = 'fixed';
        area.style.opacity = '0';
        const host = (dialog && dialog.open) ? dialog : document.body;
        host.append(area);
        area.focus({ preventScroll: true });
        area.select();
        const ok = document.execCommand('copy');
        area.remove();
        if (dialog && dialog.open) shareBtn.focus({ preventScroll: true });
        showToast(ok ? msg.shareCopied : msg.shareFailed);
      } catch {
        showToast(msg.shareFailed);
      }
    };
  }

  window.addEventListener('keydown', e => {
    if (backdrop && backdrop.isFraming()) return;
    if (e.key === 'Tab') {
      setImmersive(false);
      clearTimeout(immersiveTimer);
    }
  }, true);

  window.addEventListener('keydown', e => {
    if (backdrop && backdrop.isFraming()) return;
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    const tag = e.target && e.target.tagName ? e.target.tagName.toLowerCase() : '';
    const inDialog = Boolean(dialog && dialog.open);
    if (e.key === 'Escape') {
      wakeChrome();
      return;
    }
    if (e.key === '?' && tag !== 'input' && tag !== 'textarea' && tag !== 'select') {
      e.preventDefault();
      if (inDialog) dialog.close();
      else if (dialog) {
        wakeChrome();
        dialog.showModal();
      }
      return;
    }
    if (inDialog || tag === 'input' || tag === 'textarea' || tag === 'select' || tag === 'button' || tag === 'a' || tag === 'summary') {
      return;
    }
    if (e.key === ' ') {
      e.preventDefault();
      if (!userHasInteracted) userHasInteracted = true;
      sim.pressAndRebound();
      ensureAudio();
      ensureLoop();
    } else if (e.key === 'c' || e.key === 'C') {
      e.preventDefault();
      sim.settleEquilibrium();
      stopLoop();
      renderFrame();
      suspendAudio();
      showToast(currentMessages().settledToast);
    } else if (e.key === 'f' || e.key === 'F') {
      e.preventDefault();
      if (finishBtn) finishBtn.click();
    } else if (e.key >= '1' && e.key <= '4') {
      e.preventDefault();
      if (!userHasInteracted) userHasInteracted = true;
      sim.pluckCable(Number(e.key) - 1, 0.85);
      ensureAudio();
      ensureLoop();
    } else if (e.key === 'm' || e.key === 'M') {
      e.preventDefault();
      if (soundBtn) soundBtn.click();
    }
  });

  document.addEventListener('visibilitychange', () => {
    if (document.hidden) {
      if (sim.state.grabbed) sim.endTableGrab();
      stopLoop();
      suspendAudio();
    } else {
      resizeStage();
      renderFrame();
      if (!sim.state.atRest) {
        ensureLoop();
        ensureAudio();
      }
    }
  });

  window.addEventListener('pagehide', () => {
    stopLoop();
    closeAudio();
  });

  window.addEventListener('resize', () => {
    resizeStage();
    renderFrame();
  });

  globalThis.webAppCanReload = () => !sim.state.grabbed && !(backdrop && backdrop.isFraming());

  // Boot cleanly in anti-gravity tensegrity static equilibrium (atRest = true, zero idle CPU!)
  translate();
  initRenderer();
  resizeStage();
  renderFrame();
})();
