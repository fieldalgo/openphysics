# Fixed

## English

- galerkin: **a 2D contact master behind the slave is refused.** A master lying behind the slave in the reference configuration (for example a floor under the bottom of a block whose top is the slave, rigid or elastic) was paired through the body and gave a large tensile force without a word. `solve_frictionless_contact_2d` and `solve_frictional_contact_2d` now raise a ValueError naming the pair and the slave edge. [Limits](docs/packages/galerkin/contact2d.md#limits).

## 한국어

- galerkin: **slave 뒤에 있는 2D 접촉 master를 거절합니다.** 기준 형상에서 slave 뒤에 있는 master(예: 윗면이 slave인 블록의 바닥 아래 바닥판, 강체든 탄성체든)가 몸체를 지나 짝지어져, 경고 없이 큰 인장력을 냈습니다. `solve_frictionless_contact_2d`와 `solve_frictional_contact_2d`는 이제 그 쌍과 slave 변을 적은 ValueError를 냅니다. [한계](packages/galerkin/contact2d.md#한계).
