# Changed

## English

- `simcase`: **Studio 3D and the geometry lab page say an estimated mesh time in one formatter, rounded up, as "about N s" (experimental).** The two pages used to word the same estimate differently: the lab rounded it to the nearest ("about 10 s" for 14.4 s), Studio said "up to about …". Now both round up and never show less than the estimate. Under 60 s the time reads in whole seconds (44.4 s reads *about 45 s*); from 60 s it reads in whole minutes (60.1 s reads *about 2 min*), so from a minute on the words can be up to twice the estimate. A value that is not a number of seconds reads *time not estimated*. The "under a minute" size of an estimate refusal is offered only when the first size reads a minute or more. This applies in Messages, Mesh 1, the header's *Meshing (expected …)* and the lab's estimate line. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D와 형상 실험 페이지가 추정 메시 시간을 한 형식으로 올림해 "about N s"로 말합니다(실험적).** 전에는 두 페이지가 같은 추정을 다르게 말했습니다: 실험 페이지는 가장 가까운 값으로 반올림했고(14.4 s에 "about 10 s"), Studio는 "up to about …"라고 했습니다. 이제 둘 다 올림하므로 추정보다 작게 보이지 않습니다. 60 s 미만은 초 단위(44.4 s는 *about 45 s*), 60 s부터는 분 단위(60.1 s는 *about 2 min*)이므로 1분부터는 말이 추정의 두 배까지 될 수 있습니다. 초로 된 수가 아닌 값은 *time not estimated*로 읽힙니다. 추정 거부의 "under a minute" 크기는 첫 크기가 1분 이상일 때만 제안합니다. Messages, Mesh 1, 머리글의 *Meshing (expected …)*, 실험 페이지의 추정 줄에 모두 적용됩니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
