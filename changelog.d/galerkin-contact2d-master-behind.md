# Fixed

## English

- galerkin: **a 2D contact master behind the slave is refused.** A master lying behind the slave in the reference configuration (for example a floor under the bottom of a block whose top is the slave, rigid or elastic) was paired through the body and gave a large tensile force without a word. `solve_frictionless_contact_2d` and `solve_frictional_contact_2d` now raise a ValueError naming the pair and the slave edge when a master piece lies deeper behind the slave than half the slave body's thickness along its inward normal; a press fit stays far below that. [Limits](docs/packages/galerkin/contact2d.md#limits).

## 한국어

- galerkin: **slave 뒤에 있는 2D 접촉 master를 거절합니다.** 기준 형상에서 slave 뒤에 있는 master(예: 윗면이 slave인 블록의 바닥 아래 바닥판, 강체든 탄성체든)가 몸체를 지나 짝지어져, 경고 없이 큰 인장력을 냈습니다. `solve_frictionless_contact_2d`와 `solve_frictional_contact_2d`는 이제 master 조각이 안쪽 법선을 따른 slave 몸체 두께의 절반보다 깊이 slave 뒤에 있으면 그 쌍과 slave 변을 적은 ValueError를 냅니다. 억지 끼움은 그보다 훨씬 얕습니다. [한계](packages/galerkin/contact2d.md#한계).
