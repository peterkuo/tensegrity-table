import assert from 'node:assert/strict';
import { createRequire } from 'node:module';

const {
  TensegritySim,
  GEOM,
  PRETENSION_CENTRAL,
  PRETENSION_OUTER
} = createRequire(import.meta.url)('../app.js');

// 1) Exact static force & torque equilibrium at rest (central hanging tendon balances gravity + 3 outer cables)
{
  const sim = new TensegritySim();
  const kin = sim.computeKinematics();
  // Verify anti-gravity floating gap: lower mast tip is strictly ABOVE upper hook tip with zero rigid contact!
  assert.ok(GEOM.lowAnchor0[1] > kin.cables[0].b[1] + 0.35, 'Lower mast tip must sit strictly above upper table hook');
  assert.ok(Math.abs(sim.state.tensions[0] - PRETENSION_CENTRAL) < 1e-4);
  for (let i = 1; i <= 3; i++) {
    assert.ok(Math.abs(sim.state.tensions[i] - PRETENSION_OUTER) < 1e-4);
  }
  for (let step = 0; step < 120; step++) sim.step(1 / 60);
  assert.equal(sim.state.atRest, true, 'Equilibrium pose must remain completely motionless');
  assert.ok(Math.abs(sim.state.pos[1] - GEOM.topEqY) < 1e-5);
}

// 2) Unilateral cable physics: pressing floating table down makes 3 outer cables go slack (T_1..3 == 0) while central tendon carries > 80 N!
{
  const sim = new TensegritySim();
  sim.beginTableGrab();
  sim.updateTableGrab(0, -0.065, 0, 0);
  for (let i = 0; i < 45; i++) sim.step(1 / 60);

  assert.ok(sim.state.tensions[0] > 80, `Central suspension tendon must carry increased load (got ${sim.state.tensions[0]})`);
  for (let i = 1; i <= 3; i++) {
    assert.equal(sim.state.tensions[i], 0, `Outer cable ${i} must go slack (zero compressive push) when pressed below L0`);
    assert.ok(sim.state.slacks[i] > 0.01, `Outer cable ${i} must record positive geometric slack bow`);
  }

  // Release -> elastic 6-DOF rebound converging back to taut equilibrium atRest = true
  sim.endTableGrab();
  let maxReboundY = -Infinity;
  for (let i = 0; i < 480; i++) {
    sim.step(1 / 60);
    if (sim.state.pos[1] > maxReboundY) maxReboundY = sim.state.pos[1];
  }
  assert.ok(maxReboundY > GEOM.topEqY + 0.005, 'Table must rebound elastically above equilibrium on release');
  assert.equal(sim.state.atRest, true, '6-DOF oscillation must damp cleanly to atRest = true');
}

// 3) 6-DOF yaw twist & lateral tilt restoring stability
{
  const sim = new TensegritySim();
  sim.beginTableGrab();
  sim.updateTableGrab(0.08, -0.02, 0.26, 0.16);
  for (let i = 0; i < 40; i++) sim.step(1 / 60);
  sim.endTableGrab();

  for (let i = 0; i < 520; i++) sim.step(1 / 60);
  assert.equal(sim.state.atRest, true, 'Tilted & twisted table must self-right to equilibrium');
  assert.ok(Math.hypot(...sim.state.rot) < 1e-3);
}

// 4) Plucked cable transverse standing-wave excitation & decay + 50-round fuzz stability (zero NaN/Infinity)
{
  const sim = new TensegritySim();
  sim.pluckCable(2, 0.9);
  assert.equal(sim.state.atRest, false);
  sim.step(1 / 120);
  assert.ok(Math.abs(sim.state.cableVibPos[2]) > 0.0005, 'Plucked steel cable must develop transverse displacement');

  let seed = 91823;
  const rand = () => {
    seed = (seed * 1664525 + 1013904223) >>> 0;
    return seed / 0xffffffff;
  };
  for (let r = 0; r < 50; r++) {
    sim.pressAndRebound();
    sim.pluckCable(r % 4, rand());
    sim.step(0.18); // verify background tab large dt clamping
    for (const v of [...sim.state.pos, ...sim.state.vel, ...sim.state.rot, ...sim.state.angVel, ...sim.state.tensions]) {
      assert.ok(Number.isFinite(v), '6-DOF state component must remain finite');
    }
  }
}

console.log('tensegrity-table state-test: ALL 4 INVARIANTS PASS');
