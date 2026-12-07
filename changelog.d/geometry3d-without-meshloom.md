# Fixed

## English

- `simcase`: **a 3D component meshed through meshloom is refused by name when meshloom is not installed.** `build_mesh3d`, the 3D run kinds and, on the builder route and for general cylinders and spheres, `estimate_mesh3d` raised a bare `ModuleNotFoundError` (meshloom is no simcase dependency); they now refuse in the display's form, `E-CONTRACT` at `geometry.components.<c>` ("component '<c>': meshing it needs meshloom, which is not installed (pip install meshloom)"), after their own pre-mesh refusals. The estimate for boxes and layers samples nothing and still gives its count; Studio's check and view answer instead of failing. With meshloom installed nothing changes (744 related 3D geometry tests). [3D geometry engine](docs/packages/simcase/geometry_engine3d.md).

## 한국어

- `simcase`: **meshloom으로 메시를 만드는 3D 구성 요소는 meshloom이 설치되지 않았을 때 이름으로 거부됩니다.** `build_mesh3d`, 3D 실행 종류, 그리고 builder 경로와 일반 원기둥·구의 `estimate_mesh3d`가 맨 `ModuleNotFoundError`를 냈습니다(meshloom은 simcase의 의존성이 아님). 이제 자신의 메시 전 거부들 다음에 표시와 같은 꼴로 거부합니다: `geometry.components.<c>`에서 `E-CONTRACT`("component '<c>': meshing it needs meshloom, which is not installed (pip install meshloom)"). 상자와 층의 추정은 아무것도 샘플링하지 않으므로 개수를 그대로 줍니다. Studio의 검사와 보기는 실패하지 않고 답합니다. meshloom이 있으면 바뀌는 것이 없습니다(관련 3D 형상 시험 744개). [3D 형상 엔진](packages/simcase/geometry_engine3d.md).
