# Fixed

## English

- `meshine`: **`to_geometry_v1` keeps the open part of a hole when the geometry is in metres.** A region that shares every corner of another region's hole but fills only part of it was taken for the whole hole when the areas were below about 1e-8 in the length unit, as micrometre shapes written in metres are. The rest of the hole then became the outer region's material instead of void. The two areas are now compared by their ratio alone; geometries in µm or mm were not affected unless their areas were that small.

## 한국어

- `meshine`: **형상을 미터로 적어도 `to_geometry_v1`이 구멍의 열린 부분을 지키도록 고쳤습니다.** 다른 영역의 구멍과 꼭짓점을 모두 공유하지만 일부만 채우는 영역을, 넓이가 길이 단위로 약 1e-8보다 작으면 구멍 전체를 채우는 것으로 보았습니다. 마이크로미터 크기의 형상을 미터로 적으면 그렇습니다. 이때 구멍의 나머지가 빈 곳이 아니라 바깥 영역의 재료가 되었습니다. 이제 두 넓이를 비율로만 견줍니다. µm나 mm로 적은 형상은 넓이가 그만큼 작지 않으면 영향이 없었습니다.
