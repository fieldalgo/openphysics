# Fixed

## English

- `galerkin.solve_steady_heat_3d` with `thermal_contact_conductance` no longer refuses valid solutions of solids whose conductivities differ greatly. Regions of equal conductivity now take their own reference temperatures inside each strongly linked contact region (traces joined by a strong contact share the stiffer side's), and the stiffest node of a coincident set carries the common temperature. Two bodies of k = 1 and 1e8 joined by h = 1e2 or 1e8 W/(m² K), 300 K and 340 K on the ends, were refused at the heat-balance gate and are now within 7e-15 of the series heat rate; the gates (1e-10) are unchanged and a hidden heat sink is still refused. [Thermal contact](docs/packages/galerkin/thermal3d.md#finite-thermal-contact-between-solids).

## 한국어

- `thermal_contact_conductance`를 준 `galerkin.solve_steady_heat_3d`가 열전도율 차이가 큰 고체들의 유효한 해를 더는 거부하지 않습니다. 강하게 이어진 접촉 영역 안에서도 열전도율이 같은 영역마다 자기 기준 온도를 쓰고(강한 접촉으로 이어진 면은 고전도 쪽 기준을 함께 씀), 일치 절점 집합의 공통 온도는 강성이 가장 큰 절점이 맡습니다. k = 1과 1e8인 두 물체를 h = 1e2 또는 1e8 W/(m² K)로 잇고 양 끝을 300 K·340 K로 둔 경우는 열수지 검사에서 거부되었고, 이제 직렬 열류와 7e-15 이내입니다. 검사 문턱(1e-10)은 그대로이고 숨은 흡열은 여전히 거부합니다. [열접촉](packages/galerkin/thermal3d.md#고체-사이의-유한한-열접촉).
