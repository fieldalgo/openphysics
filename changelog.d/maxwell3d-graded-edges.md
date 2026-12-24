# Added

## English

- `galerkin`: **the 3D Maxwell page says how to mesh sharp metal edges, with measured gains.** At such an edge the field is singular, and even elements lose their order. For a window in a waveguide, second-order elements that are small only at the edges reach an error of 0.008 in the scattering parameters in 1 s with 16,232 unknowns; even elements need 129 s and 327,164 for 0.0085. The page gives a runnable meshloom example, names what the tools do not do yet, and advises against a port at an opening. A test compares graded meshes with mode matching. [Sharp metal edges](docs/packages/galerkin/maxwell3d.md#sharp-metal-edges-grade-the-mesh).

## 한국어

- `galerkin`: **3D Maxwell 문서가 날카로운 금속 모서리를 메시로 나누는 방법과 잰 이득을 알려 줍니다.** 이런 모서리에서는 장이 특이해 고른 요소가 제 차수를 잃습니다. 도파관 속 창에서 모서리에서만 작은 2차 요소는 미지수 16,232개로 1 s에 산란 계수 오차 0.008을 냅니다. 고른 요소로 0.0085를 내려면 327,164개로 129 s가 걸립니다. 문서에는 실행되는 meshloom 예제, 아직 도구에 없는 것, 포트를 열린 끝에 두지 말라는 조언이 있습니다. 시험은 차등 메시를 모드 정합과 비교합니다. [날카로운 금속 모서리](packages/galerkin/maxwell3d.md#날카로운-금속-모서리-메시를-모서리에서-촘촘하게).
