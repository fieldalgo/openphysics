# Added

## English

- Studio CAD, server side: **a second-order structural study can be solved on elements whose edges follow the CAD's round faces** (`"element_shape": "curved"`, a draft of the version 16 document; Studio's screens and the CAD worker's reader do not offer it yet). The middle node of every edge on a round face goes to the point the worker gives, the nodes inside are moved where an element would fold (together, then one by one where that spoils an element), and every element is proved free of folds before the solve. A quarter tube under pressure, meshed at a twentieth of its diagonal, moves within 0.006 % of the exact value, against 0.4 % with straight edges. A face whose mesh is too coarse to bend goes back to straight edges as a whole and is listed in the record; when it carries a condition, the run is refused with a curve tolerance to try. Results without the key are unchanged, byte for byte.
- `galerkin`: `CurvedMesh3D` gives its faces' integrals: `face_shape_areas`, `face_shape_products` and `face_area_vectors`.

## 한국어

- Studio CAD 서버: **2차 요소 구조 스터디를, 변이 CAD의 둥근 면을 따라가는 요소로 풀 수 있습니다**(`"element_shape": "curved"`, 버전 16 문서의 초안. Studio 화면과 CAD 워커의 읽기는 아직 이 키를 받지 않습니다). 둥근 면 위 모든 변의 중간 절점은 워커가 준 점에 놓고, 요소가 접힐 곳에서는 안쪽 절점을 옮기며(함께 옮기고, 그 때문에 망가진 요소가 있으면 하나씩), 풀기 전에 어떤 요소도 접히지 않음을 증명합니다. 대각선의 20분의 1 크기로 나눈 사분의 일 관은 압력을 받을 때 정확한 값과 0.006 % 안에서 움직입니다(곧은 변은 0.4 %). 메시가 너무 거칠어 휠 수 없는 면은 면 전체를 곧은 변으로 되돌려 기록에 적습니다. 그 면에 조건이 걸려 있으면 풀지 않고, 써 볼 곡면 허용 오차를 알려 줍니다. 이 키가 없는 결과는 바이트까지 그대로입니다.
- `galerkin`: `CurvedMesh3D`가 면 적분을 줍니다: `face_shape_areas`, `face_shape_products`, `face_area_vectors`.
