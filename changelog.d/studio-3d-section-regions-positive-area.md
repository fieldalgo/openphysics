# Changed

## English

- `simcase` Studio: **a 3D section lists a region only where the plane meets it in positive area.** `POST /api/model3d/section` listed under `regions` every region whose closed extent held the plane, so a plane that only touched a sloped extrude along its corner edge listed it. A region is now met when the closed plane meets it in a set of positive area: a plane on a face of a region still meets it (a plane on a layer interface lists both layers), a plane touching along a line or at a point does not, and a plane through the inside of a profile that meets its outline at vertices only (along a diagonal) meets the region. Box and layer documents are answered as before (994 planes compared, 0 differences). [3D view](docs/packages/simcase/studio_3d.md#what-it-sends-and-answers).

## 한국어

- `simcase` Studio: **3D 단면은 평면이 넓이가 양수인 집합에서 만나는 영역만 나열합니다.** `POST /api/model3d/section`은 닫힌 범위가 평면을 포함하는 모든 영역을 `regions`에 나열해서, 기운 압출의 모서리 변에만 닿는 평면도 그 압출을 나열했습니다. 이제 닫힌 평면이 영역과 넓이가 양수인 집합에서 만날 때 그 영역을 만난 것으로 봅니다. 영역의 면 위에 놓인 평면은 여전히 그 영역을 만나고(층 경계 위의 평면은 두 층을 모두 나열), 선이나 점으로만 닿는 평면은 만나지 않으며, 단면 안쪽을 지나면서 윤곽과 꼭짓점에서만 만나는 평면(대각선을 따르는 평면)은 그 영역을 만납니다. 상자와 층 문서의 답은 전과 같습니다(평면 994개 비교, 차이 0). [3D 보기](packages/simcase/studio_3d.md#보내는-것과-응답).
