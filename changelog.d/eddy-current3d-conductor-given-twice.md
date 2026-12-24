# Fixed

## English

- `simcase`, `galerkin`: **a 3D conductor given twice is refused.** `em.eddy_current3d` returned a resistance of 8.5e9 Ω for 3.5e-6 Ω, without a word, when a document gave one conductor under two names: the impedance is the inverse of a singular matrix. A cross-shaped conductor given as two entries that share a terminal had its resistance 37 % high. `em.eddy_current3d` and `em.transient_eddy3d` now refuse two entries that drive the same piece of metal, and name both; strands that touch, as two regions, are still accepted. `galerkin.eddy_current3d` itself refuses only an admittance matrix that is singular, not conductors that share metal between different terminals. [Conductors](docs/packages/simcase/em_magnetic3d.md#conductors).

## 한국어

- `simcase`, `galerkin`: **두 번 적은 3D 도체를 거부합니다.** 문서가 도체 하나를 두 이름으로 적으면 `em.eddy_current3d`가 3.5e-6 Ω 대신 8.5e9 Ω을 말없이 돌려주었습니다. 임피던스가 특이 행렬의 역이기 때문입니다. 단자 하나를 나눠 쓰는 두 항목으로 적은 십자 모양 도체는 저항이 37 % 높았습니다. 이제 `em.eddy_current3d`와 `em.transient_eddy3d`는 같은 금속 덩어리를 구동하는 두 항목을 두 이름을 대며 거부합니다. 영역이 둘인 맞닿은 가닥은 그대로 받습니다. `galerkin.eddy_current3d` 자체는 어드미턴스 행렬이 특이한 것만 거부하며, 다른 단자 사이에서 금속을 함께 쓰는 도체는 거부하지 않습니다. [도체](packages/simcase/em_magnetic3d.md#도체).
