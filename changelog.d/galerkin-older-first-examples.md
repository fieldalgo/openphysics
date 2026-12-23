# Fixed

## English

- Docs: **the first example of every `galerkin` page runs as printed.** The first code of 34 older pages used a mesh, node lists or a result that the page did not build, so a copy stopped at a `NameError`; it now imports what it uses and builds a small mesh; the solver calls keep their meaning. The examples of [plate and shell buckling](docs/packages/galerkin/plate_shell_buckling.md), [plate and shell modes](docs/packages/galerkin/plate_shell_modes.md) and [electrostatic actuation](docs/packages/galerkin/electrostatic_actuation.md) take coarser meshes and finish in about 2 s.

## 한국어

- 문서: **모든 `galerkin` 문서의 첫 예제가 적힌 그대로 실행됩니다.** 오래된 문서 34개의 첫 코드는 문서가 만들지 않은 메시, 절점 목록, 결과를 써서, 복사해 돌리면 `NameError`로 멈췄습니다. 이제 쓰는 것을 모두 import하고 작은 메시를 만듭니다. 풀이 함수 호출의 뜻은 그대로입니다. [판과 셸의 좌굴](packages/galerkin/plate_shell_buckling.md), [판과 셸의 모드](packages/galerkin/plate_shell_modes.md), [정전 구동](packages/galerkin/electrostatic_actuation.md)의 예제는 메시를 성기게 해 약 2초에 끝납니다.
