# Future work

Open directions for the Certified Cut Index, collected from the paper (Discussion, Limitations, Conclusion)
and from the discussions after the review. Each item says what is missing and, where known, a route.

## Generality

1. **General triangle meshes in R^3 (cut planes instead of cut lines).**
   The chart may not be needed: on any mesh in R^3, d(p,q) >= |PQ| holds without a chart, a path between points
   on opposite sides of an axis-parallel plane crosses it, and the window and ellipse lemmas hold with 3-D boxes
   and ellipsoids. Runs become curves of plane ∩ mesh, possibly closed loops (a closed run needs an LB term
   between its last and first portal). Exact solvers (MMP, VTP) already work on any triangle mesh.
   Unverified: check every proof with this in mind. Open: index size on folded surfaces (fingers, thin sheets),
   where the chord is weak, windows are wide and a plane may cut the mesh in many long loops. Experiments on
   standard models (bunny, dragon, the meshes of SEP / DGG / NeuroGF) would answer it.

2. **2-D Riemannian manifolds.**
   Everything but exact labels carries over to a manifold with a global chart where g >= λ² I (size bounds also
   need g <= Λ² I). Closed surfaces need an atlas and separating cuts (genus g: 2g extra cuts to a disk).
   The missing piece is a solver whose error is bounded rigorously (see 3).

2a. **Abstract setting: certified distance indexes for planar length spaces** (a candidate next paper).
   The mesh enters the proofs only as the solver's input and as the finite set of indexed points. The theory
   seems to need only:
   1. a length space X with a chart φ: X → U ⊂ R², a homeomorphism onto a planar domain, with
      d(p,q) >= λ|φ(p) − φ(q)| (bound (1): window lemma, ellipse lemma, chord);
   2. an *upper* bound on the arc length A of each cut curve between portals (A is subtracted in the LB, so
      overestimating it only makes the LB more cautious);
   3. a solver with bounded error, ℓ⁻ <= d(u,p) <= ℓ⁺: UB uses ℓ⁺ (a real path), the LB uses ℓ⁻
      (too-long labels break the LB, too-short ones break UB); exact solvers are the case ℓ⁻ = ℓ⁺;
   4. a finite set of indexed points, with arbitrary points answered as in A2A (Theorem 4), from computable
      upper bounds on d(p, a) to nearby indexed points a (lengths of explicit curves).
   Then the sandwich lemma and Theorem 1 appear to carry over verbatim, with the interval around the distance in
   X itself, widened by ℓ⁺ − ℓ⁻. To check: redo Theorems 1–4 in this setting; in the window lemma μ_C is a
   graph distance on the mesh and must become any computable upper bound on the region's diameter.
   - **First example: the plane with polygonal obstacles** (Euclidean shortest paths). λ = 1, the chart is the
     identity, and there are exact solvers (visibility graph, Hershberger–Suri continuous Dijkstra), so the
     certificate should hold with no caveat. Our obstacle terrains generalise it.
   - **Second example: smooth Riemannian metrics** with a validated ODE solver (see 2 and 3).
   - Limits: one chart needs X homeomorphic to a planar domain (closed surfaces need an atlas, 1); size bounds
     need g <= Λ² I and few runs; bounded-error solvers usually cost more than exact polyhedral ones.

3. **Labels with bounded error, and a certified LB for weighted terrains.**
   Today the weighted index (a piecewise constant conformal metric) certifies only UB, because Steiner-graph
   labels are lengths of graph paths, so they exceed the true distance by an unknown amount, and an LB term
   built from too-long labels can exceed d.
   Any label error bound e can be subtracted in each LB term, exactly like the decoding error of coded labels
   (`lbsub_q`). Routes: a validated geodesic solver (interval arithmetic / a posteriori bounds), or a
   discretisation with a proved distortion 1 ± η (Aleksandrov–Maheshwari–Sack gives (1+ε) for Steiner graphs on
   weighted surfaces), giving [(1−η)LB, (1+η)UB].

4. **Validated floating point.**
   The guarantees are proved in exact arithmetic and validated, not proved, in floating point: the storage
   margins cover rounding of the stored labels but not the solvers' own rounding. Validated enclosures for
   MMP / VTP would make the certificate a proof.

## Size and build

5. **Near-linear size with guarantees.**
   Uncapped: Θ(n^1.5) labels. Capped: near-linear only for bounded slope, detour and number of runs, and
   relies on refine. Djidjev–Sommer is asymptotically smaller in theory. Routes: Thorup-style covers did not pay
   off in practice; a tighter refine-locality bound (Theorem 3 is loose), or a hierarchy whose top cuts are
   cheaper (the shifted hierarchy wins on size from 1M faces but loses on error).

6. **Faster build.**
   One exact sweep per portal dominates (hours at 0.5M faces). Ideas: share sweeps between neighbouring
   portals (one multi-source sweep with per-portal windows), reuse a sweep for several cuts, GPU sweeps,
   cheaper top cuts.

7. **Parallel scaling beyond 16 threads.**
   The build stops scaling at ~16 threads (memory bandwidth, two sockets). NUMA-aware placement of the
   solvers, or distributing the top cuts over nodes.

8. **Obstacle-heavy terrains.**
   Walls make the build 2.5× longer (wider windows from detours). Cuts aligned with the obstacles, or a
   hierarchy that prefers cuts through free space.

## Features

9. **Path reporting.** The index returns distances only. UB is the length of a path s -> p -> t through the
   minimising portal p, but labels store numbers, not paths. Storing every label's geodesic as a polyline is
   out of the question (many labels per vertex, each geodesic crosses tens to hundreds of edges).
   - *Parent tree (preferred).* The geodesic from portal p to vertex v is a chain of straight pieces between
     pseudo-sources (saddle or boundary vertices). Store per label (v, p) one parent: the last pseudo-source u
     on that geodesic, or "direct from p". The prefix p -> u is the geodesic of label (u, p), so the parents
     form a tree and the path is recovered by following them. The MMP/VTP sweeps of the build already know
     each window's pseudo-source (the usual MMP backtrace), so the build barely changes. Each straight piece
     u -> v is traced face by face in the unfolding (store the direction or recover it by a local unfolding).
   - *Cost (estimate, not measured).* A parent is a vertex id local to the ellipse sub-mesh, about 2-3 bytes
     against about 1 byte per label after closed-loop coding, so the index grows roughly 3-4x. Make it an
     option: a distance-only index and an index with paths. Near tables need parents too; otherwise near
     pairs fall back to one small local exact sweep. Distance queries stay at microseconds; reporting a path
     costs time linear in its number of edge crossings, as for any method that outputs paths.
   - *Zero-memory fallback.* Neighbouring vertices have labels to the same portal, so a path can be
     descended greedily from t to p along the label field. The result is an actual surface path whose length
     can be measured and compared with UB, but not a geodesic.
   - *Without either.* Two exact sweeps from s and t on their ellipse sub-meshes (current text of the paper).

10. **Dynamic terrains.** The index is static. Updates (UP-Oracle's setting) need the affected cuts rebuilt:
    which cuts a change of faces touches (their windows and ellipse sub-meshes) is local, so incremental
    rebuilds look feasible.

11. **Exact proximity over many objects.** The exact mode sweeps the undecided objects; for large k or wide
    ranges a graph search (DGG) is faster. A bounded multi-target sweep, or tighter intervals for the
    candidates, would close the gap.

## Evaluation

12. **Real DEMs above 100k vertices** (e.g. swissALTI3D 0.5 m, USGS 3DEP 1 m). The 5M-face terrain is a
    resampling of TJ with no added relief. Needs permission to download the tiles.

13. **Proof check of Theorem 3 (refine locality)**, added after the review.
