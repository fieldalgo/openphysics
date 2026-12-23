# Added

## English

- `galerkin`: **Liquid-metal flow along a duct in a transverse magnetic field (low magnetic Reynolds number).** `galerkin.mhd_duct` solves the fully developed laminar flow and the electric potential in any section, with insulating, thin conducting or perfectly conducting walls, for a given pressure gradient or flow rate. `rectangular_duct_mesh` grades a rectangle into the Hartmann and side layers, and a warning names walls whose layers have too few cells. Registered before the code and met: the ducts of Shercliff and Hunt up to Hartmann number 15,000 within 6.1e-4 (9.2e-5 refined once), four different walls, and the signs of current and potential. Not covered: fields that change along the duct, turbulence, heat, and the induced field. `refsol.mhd_duct` has the series solutions and `physmat` six new quantity names. [Liquid-metal duct flow](docs/packages/galerkin/mhd_duct.md).

## 한국어

- `galerkin`: **가로 자기장 속 액체금속의 관로 유동(저자기 레이놀즈수)이 생겼습니다.** `galerkin.mhd_duct`가 임의 단면에서 완전 발달 층류와 전위를 풉니다. 벽은 절연, 얇은 전도, 완전 전도이고 압력 기울기나 유량을 줍니다. `rectangular_duct_mesh`가 직사각형을 Hartmann 층과 측벽층에 맞게 나누며, 층의 칸이 모자란 벽은 경고가 이름을 댑니다. 코드보다 먼저 등록한 기준을 모두 충족합니다: Hartmann 수 15,000까지 Shercliff와 Hunt의 관로 6.1e-4(한 번 세분하면 9.2e-5), 네 벽이 모두 다른 관로, 전류와 전위의 부호. 관로를 따라 변하는 자기장, 난류, 열, 유도 자기장은 다루지 않습니다. `refsol.mhd_duct`에 급수해가, `physmat`에 새 물리량 이름 여섯이 있습니다. [액체금속의 관로 유동](packages/galerkin/mhd_duct.md).
