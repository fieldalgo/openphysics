# Fixed

## English

- `simcase` Studio: **a curved study's estimate before meshing allows 1.11 times the straight tetrahedra, up from 1.06.** On 35 measured meshes, small curved meshes split more elements than the first measurement showed: 827-9999-907 at D/15 has 2,451 curved tetrahedra against 2,221 straight (1.104). Large meshes stay at 1.000 to 1.016. No run was wrongly accepted before, since the estimate's own factor of 1.86 covered the difference; the value now follows its rule of "the largest measured". [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio: **휘어진 스터디의 메시 전 추정이 곧은 사면체의 1.06배가 아니라 1.11배를 허용합니다.** 잰 메시 35개에서, 작은 휘어진 메시는 처음 잰 것보다 요소를 더 나눕니다. 827-9999-907, D/15에서 휘어진 사면체는 2,451개, 곧은 사면체는 2,221개(1.104)입니다. 큰 메시는 1.000~1.016에 머뭅니다. 추정 자체의 계수 1.86이 그 차이를 덮었으므로 전에 잘못 받아들여진 실행은 없었습니다. 이제 값이 «잰 것 중 가장 큰 값»이라는 규칙을 따릅니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
