# Changed

## English

- `simcase`: **Studio 3D rounds an estimated mesh time up, never down.** The estimate is an upper bound, so its words now round it up. Under 60 s it reads in whole seconds: 44.4 s reads *up to about 45 s*, where it read *44 s*, and 59.4 s reads *up to about 60 s*. From 60 s it reads in whole minutes: 60.1 s reads *up to about 2 min*. This applies in Messages, Mesh 1 and the header's *Meshing (expected …)*. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D는 추정 메시 시간을 내리지 않고 올립니다.** 추정은 상한이므로 그 말도 이제 올림합니다. 60 s 미만은 초 단위로 읽힙니다: 44.4 s는 *44 s* 대신 *up to about 45 s*로, 59.4 s는 *up to about 60 s*로 읽힙니다. 60 s부터는 분 단위로 읽힙니다: 60.1 s는 *up to about 2 min*으로 읽힙니다. Messages, Mesh 1, 머리글의 *Meshing (expected …)*에 모두 적용됩니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
