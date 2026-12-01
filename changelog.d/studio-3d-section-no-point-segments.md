# Fixed

## English

- `simcase` Studio: **the 3D section lists a face only where the plane shares a segment of positive length with it.** Where a plane only touched a vertex of a trapezoid or polygon extrude's top or bottom face, `POST /api/model3d/section` returned a zero-length segment and listed that face (for example the plane y = 3 through a triangle extrude whose apex is at x = 3, y = 3: faces 1 and 2). It no longer does; an edge of a face lying in the plane still counts. Checked against an exact oracle on nine extrude documents and 36 seeded planes through their vertices and between them. [3D view, what it sends and answers](docs/packages/simcase/studio_3d.md#what-it-sends-and-answers).

## 한국어

- `simcase` Studio: **3D 단면은 평면이 면과 길이가 양수인 선분을 함께 가질 때만 그 면을 나열합니다.** 평면이 trapezoid나 polygon extrude의 윗면이나 아랫면의 꼭짓점에만 닿을 때 `POST /api/model3d/section`이 길이 0인 선분을 내고 그 면을 나열했습니다(예: 꼭짓점이 x = 3, y = 3에 있는 삼각형 extrude를 지나는 평면 y = 3에서 면 1과 2). 이제 그러지 않으며, 평면에 놓인 면의 모서리는 여전히 셈에 듭니다. 아홉 extrude 문서와 그 꼭짓점을 지나거나 그 사이를 지나는 시드 평면 36개에서 정확한 오라클과 비교해 확인했습니다. [3D 보기, 보내는 것과 응답](packages/simcase/studio_3d.md#보내는-것과-응답).
