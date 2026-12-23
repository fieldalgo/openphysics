# Added

## English

- `galerkin.elastohydrodynamic`: **elastohydrodynamic lubrication of circular and elliptic point contacts.** `solve_point_contact` computes the film, the pressure and the friction between a ball and its race, or any two bodies that touch at a point, for a prescribed force: steady, isothermal, smooth surfaces, with the oils of the line contact. 134 of 144 steel contacts up to 2.2 GPa are solved on the default grid, half of them within 5 s, and the result estimates the error of its film. Most registered criteria are met: 12 published film ratios within 2.6 %, the returned film and flow checked against the equations by separate code. Four bounds are recorded as missed and one row as not decidable. Among the missed is one published ellipse whose film comes out 5 to 6 % higher; its published grid leaves the contact short of oil, and on that grid the values agree within 0.3 %. [Elastohydrodynamic point contact](docs/packages/galerkin/elastohydrodynamic_point.md).

## 한국어

- `galerkin.elastohydrodynamic`: **원형·타원 점접촉의 탄성유체윤활.** `solve_point_contact`은 정한 힘에서 볼과 궤도처럼 한 점에서 만나는 두 물체 사이의 막, 압력, 마찰을 계산합니다. 정상·등온이고 표면은 매끄러우며, 기름 법칙은 선접촉과 같습니다. 2.2 GPa까지의 강철 접촉 144개 가운데 134개가 기본 격자에서 풀리고, 절반은 5초 안에 풀립니다. 결과는 막의 오차도 추정합니다. 등록한 기준은 대부분 충족합니다. 발표된 막의 비 12개와 2.6 % 안에서 맞고, 돌려준 막과 유량은 따로 쓴 코드로 방정식과 대조했습니다. 한계를 넘은 네 가지와 판정할 수 없는 한 줄은 그대로 기록했습니다. 그중 발표된 타원 하나는 막이 5~6 % 두껍게 나옵니다. 발표된 격자에서는 이 접촉에 기름이 모자라며, 같은 격자에서는 0.3 % 안에서 맞습니다. [탄성유체윤활 점접촉](packages/galerkin/elastohydrodynamic_point.md).
