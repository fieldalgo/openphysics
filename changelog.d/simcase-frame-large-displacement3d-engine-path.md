# Added

## English

- simcase: **large-displacement frames on the engine's checked path control.** `mechanics.frame_large_displacement3d` reads the engine's `stop_reason`: an arc-length path that uses `max_steps` before its stop condition raises `E-PATH-STOPPED` at `path.arc_length`. Both of the engine's jump warnings of a load-controlled step become one `W-PATH-JUMP` per load factor. A frame the engine finds to be a mechanism before the path starts is refused (`E-CONTRACT`, the free motions named by node). A new warning, `W-COARSE-COMPRESSED-MEMBER`, marks a compressed beam whose straight run has fewer elements than `galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER` (128 codes). [Large-displacement 3D frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase: **엔진의 검사된 경로 제어 위의 대변위 골조.** `mechanics.frame_large_displacement3d`가 엔진의 `stop_reason`을 읽습니다: 멈춤 조건 전에 `max_steps`를 다 쓴 호장법 경로는 `path.arc_length`에서 `E-PATH-STOPPED`를 냅니다. 하중 제어 단계에 대한 엔진의 두 건너뜀 경고는 하중 계수마다 `W-PATH-JUMP` 하나가 됩니다. 경로가 시작하기 전에 엔진이 메커니즘으로 찾은 골조는 거부합니다(`E-CONTRACT`, 자유 운동을 절점으로 이름 붙임). 새 경고 `W-COARSE-COMPRESSED-MEMBER`는 곧은 줄의 요소 수가 `galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER`보다 적은 압축 보를 표시합니다(코드 128개). [대변위 3D 골조](packages/simcase/frame_large_displacement3d.md).
