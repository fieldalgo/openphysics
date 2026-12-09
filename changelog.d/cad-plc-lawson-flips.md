# Fixed

## English

- Studio CAD: **curved faces reach the mesher without sides it cannot keep.** Inside a curved face, the CAD worker now replaces a side whose two opposite angles add up to more than 180° by the other diagonal of its two triangles. The mesher keeps every side of a curved face and had to recover such a side with a point on it that it could not move, which failed near a sphere's poles (a hollow sphere at h = 1 mm) and left thin tetrahedra elsewhere; the smallest tetrahedra of the curved models measured grow or stay the same, except a cone in its seat without a curve tolerance (still above 10⁻⁴ h³). [CAD document version 6](docs/packages/simcase/cad_document_v6.md#13-implementation-notes).

## 한국어

- Studio CAD: **곡면이 메시 생성기가 지킬 수 없는 변 없이 넘어갑니다.** CAD 작업기는 이제 곡면 안에서 마주 보는 두 각의 합이 180°보다 큰 변을 두 삼각형의 다른 대각선으로 바꿉니다. 메시 생성기는 곡면의 모든 변을 지키므로 그런 변을 옮길 수 없는 점을 넣어 복구해야 했고, 구의 극 근처에서는 실패했으며(h = 1 mm의 속빈 구) 다른 곳에서는 얇은 사면체를 남겼습니다. 잰 곡면 모델의 가장 작은 사면체는 커지거나 그대로이며, 곡선 허용 오차 없는 자리 속 원뿔만 예외입니다(여전히 10⁻⁴ h³ 이상). [CAD 문서 버전 6](packages/simcase/cad_document_v6.md#13-구현-메모).
