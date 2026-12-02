# Fixed

## English

- `galerkin.solve_steady_heat_3d` no longer refuses valid solutions of solids whose conductivities differ greatly. Each region of equal conductivity with a prescribed temperature now solves for its own increment, and the terms between regions enter the right-hand side exactly; a region without a prescribed temperature takes its mean temperature as reference when a first solve fails the gates. A 1 m cube with k = 1 and 1e6 or 1e8 on its halves, 300 K and 340 K on the ends, was refused at the heat-balance gate and is now within 7e-15 of the series heat rate; the gates (1e-10) are unchanged, a component whose prescribed temperatures are all equal gives the same bits as before, and a hidden heat sink is still refused. Not applied with thermal contact, and the `motion=` path still recomputes reactions with one reference (1.4e-8 at a ratio of 1e8). [Steady 3D heat](docs/packages/galerkin/thermal3d.md#api-and-si-units).

## 한국어

- `galerkin.solve_steady_heat_3d`가 열전도율 차이가 큰 고체들의 유효한 해를 더는 거부하지 않습니다. 고정 온도가 있는 열전도율이 같은 영역마다 자기 증분으로 풀고, 영역 사이 항은 우변에 정확히 넣습니다. 고정 온도가 없는 영역은 첫 풀이가 검사에서 거부되면 그 평균 온도를 기준으로 다시 풉니다. 두 반쪽이 k = 1과 1e6 또는 1e8이고 양 끝이 300 K·340 K인 1 m 정육면체는 열수지 검사에서 거부되었고, 이제 직렬 열류와 7e-15 이내입니다. 검사 문턱(1e-10)은 그대로이고, 고정 온도가 모두 같은 성분은 이전과 같은 비트를 내며, 숨은 흡열은 여전히 거부합니다. 열접촉에는 적용하지 않으며, `motion=` 경로는 여전히 기준 하나로 반력을 다시 계산합니다(비 1e8에서 1.4e-8). [3D 정상 열](packages/galerkin/thermal3d.md#api와-si-단위).
