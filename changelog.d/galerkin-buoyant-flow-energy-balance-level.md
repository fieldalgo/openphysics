# Fixed

## English

- `galerkin`: **`galerkin.buoyant_flow`'s `relative_energy_balance` is the same at any temperature level, and a balance above 1e-2 is warned.** Its scale held the gross enthalpy flow int rho_c T u · n at the absolute level, which in kelvin grows with the zero of temperature: an open box of air (20 mm, 3 × 3, Ra 1e5, air entering through the bottom at 0.02 m/s, a wall flux) with 7.1 % of the wall heat missing read 7.1e-2 at 0 K but 1.3e-5 at 300 K, and nothing warned. The enthalpy flow is now measured from the mixed mean temperature of the entering fluid (else the fluid's mean): that box reads 7.1e-2 at both levels and warns ("energy balance"; `thermal.buoyant2d` reports it as `W-ENERGY-BALANCE`, as before from the same number). With the inlet 10 K hotter or colder than the walls the balance was 4.5e-4 and 2.7e-4 at 300 K and is now 5.6e-2 and 4.3e-2 at 0 K and 300 K. Closed cavities, with no enthalpy flow through their walls, are unchanged bit for bit; an isothermal through-flow reads 2.0e-15. [Buoyant flow in 2D](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **`galerkin.buoyant_flow`의 `relative_energy_balance`가 어떤 온도 수준에서도 같고, 1e-2를 넘는 수지는 경고합니다.** 그 척도에는 절대 수준에서 잰 엔탈피 총유량 int rho_c T u · n이 들어 있었는데, 켈빈에서는 이것이 온도의 영점과 함께 커집니다: 벽 열의 7.1 %가 사라진 열린 공기 상자(20 mm, 3 × 3, Ra 1e5, 바닥으로 0.02 m/s로 들어오는 공기, 벽 열유속)가 0 K에서는 7.1e-2였지만 300 K에서는 1.3e-5였고, 아무것도 경고하지 않았습니다. 이제 엔탈피 유량은 들어오는 유체의 혼합 평균 온도(없으면 유체의 평균)에서 잽니다: 그 상자는 두 수준에서 모두 7.1e-2이며 경고합니다("energy balance"; `thermal.buoyant2d`는 전처럼 같은 수로부터 `W-ENERGY-BALANCE`로 알립니다). 입구가 벽보다 10 K 뜨겁거나 차가우면 300 K에서 수지가 4.5e-4와 2.7e-4였고, 이제 0 K와 300 K에서 5.6e-2와 4.3e-2입니다. 벽을 지나는 엔탈피 유량이 없는 닫힌 공동은 비트 단위까지 그대로이고, 등온 관통 유동은 2.0e-15입니다. [2D 부력 유동](packages/galerkin/buoyant_flow.md).
