# v18: persistent residual-mesh execution registry

Built on merged v17. The existing single-directory exclusive execution remains
unchanged when the optional registry is not supplied. For server use, create
one shared persistent registry directory outside the source and output trees:

    mkdir -p /path/to/evidence/residual-registry

Append the following option to the native v17 command (not the preflight-only
command):

    --run-registry /path/to/evidence/residual-registry

The SHA-256 key includes case, config/inlet and executable digests, resolved
per-vessel cell counts, cycle count, initial pressures and fixed numerical
policy. It excludes paths, formatting of mesh YAML, current/reference
trajectories and proposal scores: changing these does not justify repeating
the same native computation. A different binary, physical case or mesh has
a different key.

Atomic directory creation reserves the key before starting the executable.
Workers using the same registry on a filesystem with atomic mkdir semantics
cannot launch the same key twice. The reservation records the exact identity
and output directory. After native failure or an audited completion a separate
exclusive outcome JSON records the exit or audit result and audit SHA-256.
A missing outcome is inconclusive: inspect the registered output and process
state; never delete the reservation or relaunch automatically. A failed
numerical gate is also a completed attempt, not an instruction to repeat it.
The v16 read-only audit can recheck preserved completed outputs.

This is opt-in coordination, not an authenticated archive or a guarantee across
different registry roots, binaries, dynamic dependency versions or unrecorded
runtime environments. It does not migrate existing v14/v17 evidence. Do not
rerun accepted historical cases. No additional long native trajectory or ADAN
1% closure is claimed. Three synthetic tests cover canonical identities,
persistent failed reservations and simultaneous workers. Existing serial CI
executes them through tests/test_cfl_budget.py.
