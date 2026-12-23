# Added

## English

- `simcase`: **Studio shows which CAD worker it runs.** **Installed physics** adds one line on the CAD worker (where it comes from, what its replies must carry, simcase's and the worker wheel's versions) and a warning when the worker wheel in use is another release than simcase. A refusal for a missing or mismatched worker adds where Studio found the worker, or that it looked for `OPENPHYSICS_CAD_WORKER`, then the wheel, then PATH and found none. Both come from `GET /api/model3d/cad/worker`. [CAD support](docs/packages/simcase/cad_support.md#which-worker-studio-runs).

## 한국어

- `simcase`: **Studio가 어느 CAD 작업기를 실행하는지 보여 줍니다.** **설치된 물리 모듈**에 CAD 작업기 줄 하나(어디서 찾았는지, 응답이 가져야 할 값, simcase와 작업기 휠의 버전)가 더해지고, 쓰는 작업기 휠이 simcase와 다른 릴리스이면 경고가 붙습니다. 작업기가 없거나 맞지 않을 때의 거부는 작업기를 어디서 찾았는지, 또는 `OPENPHYSICS_CAD_WORKER`, 휠, PATH 순서로 찾았고 찾지 못했다는 것을 덧붙입니다. 둘 다 `GET /api/model3d/cad/worker`에서 옵니다. [CAD 지원](packages/simcase/cad_support.md#studio가-실행하는-작업기).
