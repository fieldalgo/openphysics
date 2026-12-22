# openphysics-cad-worker

The Studio CAD worker of [OpenPhysics](https://github.com/fieldalgo/openphysics): the executable that replays
CAD documents, imports and exports STEP and writes the boundary that Studio meshes. It is built from
SolidCraft v0.55.0 (revision `021f71592a29056834e713a49926b41980b15825`) by `tools/studio_cad/build.py`.

Install it beside `simcase[studio]`; simcase finds the executable in this package when
`OPENPHYSICS_CAD_WORKER` is not set. `openphysics-cad-worker --notices` prints its third-party notices, which
are also in this distribution's `THIRD_PARTY_NOTICES`.

This wheel holds an executable and no Python extension: one wheel serves every Python 3.12 or later on its
platform.
