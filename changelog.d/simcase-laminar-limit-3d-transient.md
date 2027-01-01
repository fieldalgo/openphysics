# Added

## English

- `simcase`: **the 3D and the transient flow documents say when a straight duct is past the laminar range.** `flow.stokes3d`, `flow.navier_stokes3d`, `flow.transient_navier_stokes2d` and `flow.transient_navier_stokes3d` gave a laminar answer at a Reynolds number of 50,000 without a word, or refused it with the advice to lower the velocity. For one straight round or rectangular duct (a plane channel in 2D) the summary now gives `duct_flow`, above 2300 the run warns `W-LAMINAR-LIMIT`, and a refusal adds the Reynolds number. Other shapes, among them half and quarter models, get no number. No result changes. [3D flow](docs/packages/simcase/flow3d.md#reynolds-number-of-a-straight-duct).
- `simcase`: the description of a `flow.stokes3d` document says, as that of `flow.stokes2d`, that creeping flow leaves out inertia.

## 한국어

- `simcase`: **3D 유동 문서와 과도 유동 문서가 곧은 덕트의 유동이 층류 범위를 넘었을 때 알립니다.** `flow.stokes3d`, `flow.navier_stokes3d`, `flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`는 레이놀즈 수 50,000에서도 말없이 층류 답을 주거나, 속도를 낮추라며 거부했습니다. 이제 곧은 원형·직사각형 덕트 하나(2D는 평면 채널)이면 요약이 `duct_flow`를 주고, 2300을 넘으면 `W-LAMINAR-LIMIT`으로 경고하며, 거부문에 레이놀즈 수를 덧붙입니다. 절반·사분의 일 모델을 비롯한 다른 모양에는 숫자가 없습니다. 결과는 바뀌지 않습니다. [3D 유동](packages/simcase/flow3d.md#곧은-덕트의-레이놀즈-수).
- `simcase`: `flow.stokes3d` 문서의 설명이 `flow.stokes2d`처럼, 느린 흐름 모델은 관성을 뺀다고 알립니다.
