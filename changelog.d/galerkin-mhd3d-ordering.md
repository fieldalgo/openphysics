# Changed

## English

- `galerkin`: **3D liquid-metal flow needs a third to a half of the memory, solves about four times faster and reaches Hartmann number 100.** `solve_mhd_flow_3d` factors its systems in the order of nested dissection; every row's residual is tested at 1e-13, and otherwise the earlier factorization answers with `MhdFactorizationWarning`, which the new result field `factorization` shows. The size limit goes from 120,000 to 280,000 unknowns, about 12 GB; `MhdSizeWarning` names the memory from 120,000 on. Uniform-field ducts at Hartmann number 100 agree with the duct solver and the series within 1.7e-4 in the pressure gradient, a duct leaving a magnet with an independent finite volume solver within 2.1e-4 in the pressure drop. **Registered, not met:** the velocity on that duct's axis with conducting walls is 3.8e-2 of the mean off on 24 cells along (gate 2e-2). [Liquid-metal flow in a magnetic field](docs/packages/galerkin/mhd.md#hartmann-number-100-3d).

## 한국어

- `galerkin`: **3D 액체금속 유동의 메모리가 1/3에서 절반으로 줄고 풀이가 약 네 배 빨라졌으며, Hartmann 수 100까지 풉니다.** `solve_mhd_flow_3d`가 선형계를 중첩 분할 순서로 분해합니다. 모든 행의 잔차를 1e-13으로 검사하고, 통과하지 못하면 이전 분해가 `MhdFactorizationWarning`과 함께 답을 내며 새 결과 항목 `factorization`에 남습니다. 크기 한계는 미지수 120,000개에서 280,000개(약 12 GB)로 늘었고, 120,000개부터 `MhdSizeWarning`이 필요한 메모리를 알려 줍니다. Hartmann 수 100에서 균일 자기장 관로의 압력 기울기는 관로 해석기와 급수해에, 자석을 빠져나가는 관로의 압력 강하는 독립 유한체적 해석기에 각각 1.7e-4와 2.1e-4 안에서 맞습니다. **등록, 미충족:** 전도 벽에서 관로 축의 속도는 관로 방향 24칸일 때 평균의 3.8e-2만큼 어긋납니다(기준 2e-2). [자기장 속 액체금속 유동](packages/galerkin/mhd.md#hartmann-수-1003d).
