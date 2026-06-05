# landing

Pose a rigid *shape* (built from 3D primitives — a **box** to begin with) onto a
**surface** by letting it fall along a fixed landing direction **D**. The gravity
point **G** may only slide along the line `(G0, D)`; the shape may rotate about
**G**. We look for the rotation `R` and slide `t` that bring `G` as low as
possible along `D` without penetrating the surface, ending on **3+ support
points at zero gap** with the projection of `G` inside the support polygon (a
stability certificate).

Because gravity passes through `G` it produces no torque about `G`: the problem
is **purely geometric** (lower `G` as far as possible), and the "3 equidistant
supports + vanishing rotation" stopping rule is the optimality (KKT) condition of
that minimax. See `docs`/comments for the derivation.

## Status (v1)

| Case | Method | Active contacts | max \|gap\| | stable |
|------|--------|-----------------|-----------|--------|
| Box on tilted plane | Robust | 4 | ~5e-15 | yes |
| Box in concave bowl | Robust | 4 | ~8e-17 | yes |

Precision target was `1e-7`; the robust solver reaches machine precision on these
analytic cases. The bowl rest height matches the closed form `Gz = hz + k(hx²+hy²)`
exactly.

## Algorithm

Two solvers share the same geometry core (`computeContacts`, closest-point
projection, ray-drop):

- **Phase A — heuristic** (`solveHeuristic`): the original fixed-point idea.
  Drop the box until the lowest corner touches, take the support set, average the
  true **surface normals** there, and rotate the box so its contact face matches.
  A measurable baseline (known to plateau on curved, asymmetric contacts).
- **Phase B — robust** (`solveRobust`): a per-iteration **LP descent**
  (`maximise dt` s.t. the linearised non-penetration constraints, in a rotation
  trust region) that selects the active set with monotone descent of `G`,
  followed by **Newton polishing** on the frozen active gaps `g_i(R,t)=0` with
  exact jacobians for quadratic convergence. Stability is certified by a small
  dual-feasibility LP (`isStable`).

The contact gap and surface normal are computed by **closest-point projection**
(Newton on the analytic height field `z=f(x,y)`), so there is no tessellation
floor on precision.

### Key files

- `include/landing/` — `Pose` (so3 exp/log), `Box`, `Surface`/`Heightfield`
  (`TiltedPlane`, `Bowl`, `Dome`, `Saddle`), `Geometry`, `Lp`, `LandingSolver`.
- `src/` — `Geometry.cpp` (CPP + ray-drop), `Lp.cpp` (two-phase dense simplex,
  Bland's rule), `HeuristicSolver.cpp`, `RobustSolver.cpp`, `LandingSolver.cpp`.
- `tests/` — geometry, LP, and end-to-end landing tests (CTest).
- `apps/demo.cpp` — runs both scenarios and dumps `.obj` for visual inspection.

## Build & test

```sh
cmake -B build -DCMAKE_BUILD_TYPE=Release   # fetches Eigen 3.4 if not installed
cmake --build build -j
ctest --test-dir build --output-on-failure
./build/demo                                # writes landing_plane.obj, landing_bowl.obj
```

Requires a C++20 compiler and CMake ≥ 3.20. Eigen is found via `find_package`
or fetched automatically.

## Not yet (next steps)

High-order meshes `x(ξ,η)` + BVH broadphase; multi-start for the **global**
lowest pose; primitives beyond the box (sphere/cylinder/cone via their own CPP
conditions); edge/face contacts.
