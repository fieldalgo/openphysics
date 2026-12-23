# Fixed

## English

- CAD worker: the listing's `tree` writes `placement` null for an occurrence whose composed transform mirrors or scales
  (the kernel's own test of a rigid motion, 10⁻⁹), instead of an axis and angle that do not describe it; writes no
  negative zero in an axis or translation; and omits the rotation of a transform within the kernel's tolerance of the
  identity. Checked on two public assemblies (NIST's AM Bench plate layout and STEPcode's AS1, nested four deep): each
  product's placements agree with the boxes the listing measures on every occurrence, to 4·10⁻¹⁴ mm.

## 한국어

- CAD 작업기: 목록의 `tree`는 합성 변환이 대칭이거나 크기를 바꾸는 배치(커널 자신의 강체 판정, 10⁻⁹)에 대해, 그것을
  나타내지 못하는 축과 각 대신 `placement`를 null로 적습니다. 축과 이동에 음의 0을 적지 않고, 커널의 허용 오차 안에서
  항등인 변환은 회전을 생략합니다. 공개 조립체 둘(NIST AM Bench 판 배치, STEPcode의 AS1, 네 단계 중첩)에서 각 제품의
  배치가 목록이 모든 배치에서 잰 상자와 4·10⁻¹⁴ mm까지 맞습니다.
