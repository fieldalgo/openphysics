# Fixed

## English

- `simcase`: **the refusal of supports that let a body slide no longer leads to a clamped beam.** A beam held along y and z at both ends was told to "fix one face"; doing so gave 924 Hz where the simply supported beam has 572 Hz. Where only translations are free, the 3D mechanics types now say which component to hold. With single components held they add that a whole face held along its normal cannot turn, and to model one half instead (593 Hz on the same mesh). The refusals of the 2D types say so too. Codes and paths are unchanged. [Supports by component](docs/packages/simcase/mechanics_modes3d.md#holding-single-components).
- `simcase`: an unknown boundary name in a 3D document meshed with the irregular mesher is refused with the names of the outer faces, as on the other mesh routes.
- `galerkin`: three values given as a `thermal_conductivity` are refused with the (3, 3) tensor and `principal_tensor` named.

## 한국어

- `simcase`: **물체가 미끄러지는 지지의 거부가 이제 고정단 보로 이끌지 않습니다.** 양 끝의 y와 z를 잡은 보에 "fix one face"라고 권했는데, 따르면 단순지지 보의 572 Hz 대신 924 Hz가 나왔습니다. 이동만 풀려 있으면 3D 역학 종류는 이제 잡을 성분을 말합니다. 성분별로 잡은 문서에는 면 전체를 법선 방향으로 잡으면 돌지 못한다는 것과, 절반만 모델링하라는 말을 덧붙입니다(같은 메시에서 593 Hz). 2D 종류의 거부도 같은 말을 합니다. 코드와 경로는 그대로입니다. [성분별 지지](packages/simcase/mechanics_modes3d.md#성분별로-붙잡기).
- `simcase`: 불규칙 메셔를 쓰는 3D 문서에 없는 경계 이름을 적으면, 다른 메시 경로처럼 바깥 면의 이름을 대며 거부합니다.
- `galerkin`: `thermal_conductivity`에 값 셋을 주면 (3, 3) 텐서와 `principal_tensor`를 말하며 거부합니다.
