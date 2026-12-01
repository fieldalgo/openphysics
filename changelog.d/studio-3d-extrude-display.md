# Added

## English

- `simcase` Studio: **the 3D check, display and sections take `extrude` features.** `POST /api/model3d/check`, `/display` and `/section` answered a server error for any extrude (a rect profile failed in the coverage, a trapezoid or polygon in the display and the section). They now draw every face of the exact complex: a rectilinear face as before, a horizontal face with sloped edges and a sloped side as the exact triangles of their own vertices (`simcase.face_triangles3d`); a sloped side answers `axis: null`, `shape: "sloped"` and its `normal`. Coverage comes from the complex for every feature (`simcase.cell_features3d`), with an extrude's profile type and evaluated z range. Box and layer documents are answered byte for byte as before. On 27 documents every display triangle lies on its exact face (W1: 0 off); the float32 areas agree with the exact ones to 1e-6 except on 8 very small faces of the seeded sets (worst 1.26e-6, float32 rounding; the amended W2' bounds them). [3D view](docs/packages/simcase/studio_3d.md#checks).

## 한국어

- `simcase` Studio: **3D 확인, 표시, 단면이 `extrude` 피처를 받습니다.** `POST /api/model3d/check`, `/display`, `/section`은 압출이 하나라도 있으면 서버 오류로 답했습니다(사각형 단면은 덮임 계산에서, 사다리꼴과 다각형은 표시와 단면에서). 이제 정확한 영역 구성의 모든 면을 그립니다. 축 정렬 변만 가진 면은 예전처럼, 기운 변이 있는 수평면과 기운 옆면은 자기 꼭짓점 위의 정확한 삼각형으로 그립니다(`simcase.face_triangles3d`). 기운 옆면은 `axis: null`, `shape: "sloped"`와 `normal`로 답합니다. 덮임은 모든 피처에서 영역 구성으로 계산하며(`simcase.cell_features3d`), 압출은 단면 종류와 계산된 z 범위를 함께 답합니다. 상자와 층 문서의 답은 예전과 바이트까지 같습니다. 문서 27개에서 모든 표시 삼각형이 정확한 면 위에 있고(W1: 벗어난 것 0), float32 넓이는 시드 집합의 아주 작은 면 8개(최악 1.26e-6, float32 반올림. 고친 W2'가 한계를 정함)를 빼면 정확한 넓이와 1e-6 안에서 맞습니다. [3D 보기](packages/simcase/studio_3d.md#검사).
