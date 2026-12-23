# Changed

## English

- `simcase` Studio: **a curved study's estimate before meshing counts the curved mesh's extra tetrahedra.** A curved mesh splits elements that have two faces on one round face. On 827-9999-907 at D/20 that adds 5.5 to 5.8 % tetrahedra; on the other measured parts it adds at most 0.05 %. The expected tetrahedra of a curved study, and the unknowns, memory and time computed from them, are now 1.06 times the straight study's. Straight studies are unchanged. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio: **휘어진 스터디의 메시 전 추정이 휘어진 메시의 추가 사면체를 셉니다.** 휘어진 메시는 한 둥근 면에 두 면이 놓인 요소를 나눕니다. 그래서 827-9999-907, D/20에서 사면체가 5.5~5.8 % 늘고, 다른 잰 부품에서는 최대 0.05 % 늡니다. 이제 휘어진 스터디의 예상 사면체와 거기서 계산하는 미지수·메모리·시간은 곧은 스터디의 1.06배입니다. 곧은 스터디는 그대로입니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
