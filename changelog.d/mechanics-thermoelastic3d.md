# Added

## English

- `simcase`: **steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`).**
  - The new document kind takes the geometry, mesh routes and heat keys of `thermal.steady3d`, plus heat flux and convection on outer faces.
  - Each material gives Young's modulus, Poisson ratio and linear expansion coefficient, and the physics entry gives a stress-free temperature and `supports` (`"fixed"`, or `"roller"` on a plane face normal to x, y or z).
  - Supports that leave the body free to move or turn are refused in words before any solve, counted exactly: bodies that meet only along an edge or at a point can turn there. A solve whose free residual is out of balance is refused, not returned, as ill-conditioned: a part much longer than it is thick, or very thin layers, can cause this.
  - The result gives the largest displacement and its position, the largest von Mises stress per region, the reaction force per support, the heat values, and the nodal displacement and per-tetrahedron strain, stress and von Mises stress.
  - `simcase.solve_thermoelastic3d` solves on an existing mesh or its array read-back, bit for bit with `simcase.run`.
  - Heat flux and convection that overlap a fixed temperature or each other, or select no face, are refused with codes before any solve, in thermal.transient3d's words.
  - A steady temperature below 0 K is refused before the elastic solve; a temperature or elastic result out of floating-point range is refused, never returned. Any other refusal of the heat or elastic solver reaches `simcase.run` with a code and the solver's sentence.
  - A separate body with no fixed temperature and no convection is refused before any solve, named by its regions or layers; supports that leave a separate body free name it too.
  - A mesh above 100,000 displacement unknowns is refused before any solve; the bound is set by a compact cube and refuses some thin meshes that would fit.
  - It takes no loads yet, and P1 tetrahedra lock in bending.

  [Usage](docs/packages/simcase/mechanics_thermoelastic3d.md).

## 한국어

- `simcase`: **3D 구성 요소에서 정상 열 후 열응력을 풉니다(`mechanics.thermoelastic3d`).**
  - 새 문서 종류는 `thermal.steady3d`의 형상, 메시 경로, 열 키를 받고, 바깥 면의 열유속과 대류를 더 받습니다.
  - 재료마다 영률, 푸아송 비, 선팽창 계수를 주고, physics 항목에 응력 없는 온도와 `supports`(`"fixed"`, 또는 x, y, z에 수직인 평면의 `"roller"`)를 줍니다.
  - 물체가 움직이거나 돌 수 있게 두는 지지는 어느 풀이보다 먼저 말로 거절하며, 정확히 셉니다. 모서리나 한 점에서만 만나는 물체는 그곳에서 돌 수 있습니다. 자유 잔차가 맞지 않는 풀이는 조건이 나쁜 계로 보고 결과를 돌려주지 않고 거절합니다. 두께보다 훨씬 긴 부품이나 아주 얇은 층이 그 원인일 수 있습니다.
  - 결과는 최대 변위와 그 위치, 영역별 최대 von Mises 응력, 지지별 반력, 열 값, 절점 변위와 사면체별 변형률·응력·von Mises 응력을 줍니다.
  - `simcase.solve_thermoelastic3d`는 기존 메시나 그 배열 읽기 결과에서 `simcase.run`과 비트까지 같게 풉니다.
  - 고정 온도나 서로와 겹치거나 면을 고르지 않는 열유속과 대류는 thermal.transient3d의 문구로, 어느 풀이보다 먼저 코드와 함께 거절합니다.
  - 0 K 아래의 정상 온도는 탄성 풀이 전에 거절합니다. 부동소수점 범위를 벗어난 온도나 탄성 결과는 돌려주지 않고 거절합니다. 열 풀이나 탄성 풀이의 다른 거절은 모두 코드와 풀이기의 문장을 달고 `simcase.run`에 닿습니다.
  - 고정 온도도 대류도 없는 따로 떨어진 몸체는 어느 풀이보다 먼저 그 영역이나 층 이름을 들어 거절합니다. 따로 떨어진 몸체를 풀어 두는 지지도 그 몸체를 부릅니다.
  - 변위 미지수 100,000개 넘는 메시는 어느 풀이보다 먼저 거절합니다. 경계는 꽉 찬 정육면체로 정하므로 들어갈 얇은 메시도 일부 거절합니다.
  - 아직 하중은 받지 않고, P1 사면체는 굽힘에서 잠깁니다.

  [사용법](packages/simcase/mechanics_thermoelastic3d.md).
