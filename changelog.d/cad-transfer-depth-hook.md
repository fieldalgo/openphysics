# Added

## English

- `simcase.studio`: **the field-transfer limit uses a depth bound per curved face (CAD document version 15 section 9.4).** A plane, cylinder or cone face takes its `deviation_mm`. A sphere face takes the exact depth of its PLC triangles below the sphere fitted to its vertices, plus the fit's residual; a fit with fewer than four vertices off one plane, or a residual above 1e-6 mm, takes the torus rule. A torus or free-form face takes 1.10 times its `deviation_mm`, an empirical margin. `deviation_mm`, meshing and records are unchanged. The test hook `cad_mesh.TRANSFER_DEPTH_HOOK(mesh_role, {tag: bound_mm}) -> {tag: bound_mm}`, which no route sets, sees each mesh's bounds once, where the limit reads them; the version 15 acceptance cases TR6b and TR7 inject a bound of 0 through it. See [the CAD support page](docs/packages/simcase/cad_support.md#meshing).

## 한국어

- `simcase.studio`: **필드 전달 한계가 곡면마다 깊이 상한을 씁니다(CAD 문서 버전 15 9.4절).** 평면, 원통, 원뿔 면은 `deviation_mm`을 씁니다. 구면은 꼭짓점에 맞춘 구 아래로 PLC 삼각형이 들어간 정확한 깊이에 맞춤 잔차를 더해 쓰며, 한 평면에 있지 않은 꼭짓점이 넷보다 적거나 잔차가 1e-6 mm보다 크면 토러스 규칙을 따릅니다. 토러스와 자유곡면은 `deviation_mm`의 1.10배를 쓰며, 이는 경험적 여유입니다. `deviation_mm`, 메시 생성, 기록은 그대로입니다. 어떤 경로도 설정하지 않는 테스트용 연결점 `cad_mesh.TRANSFER_DEPTH_HOOK(mesh_role, {tag: bound_mm}) -> {tag: bound_mm}`이 한계가 상한을 읽는 자리에서 메시마다 한 번 상한을 받으며, 버전 15 인수 사례 TR6b와 TR7이 이것으로 0을 넣습니다. [CAD 지원 범위](packages/simcase/cad_support.md#메시)를 보세요.
