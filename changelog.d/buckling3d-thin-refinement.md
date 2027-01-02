# Fixed

## English

- galerkin: **Linear buckling of thin and slender parts is no longer refused when its factor was found.** `solve_linear_buckling_3d` refines the pairs whose residual is above 1e-6 by one shifted inverse-iteration step per group of near factors, and judges them by the same 1e-6. Steel plates 40 × 100 × 1 mm and 40 × 200 × 2 mm, a 40 × 100 × 0.5 mm plate on a CAD mesh and a 10 × 10 × 1500 mm column, all refused before, now solve; parts already within the limit give the same numbers. Below a thickness of about a hundredth of the length rounding alone passes the limit, and the refusal stands. See [linear buckling of 3D solids](docs/packages/galerkin/buckling3d.md).

## 한국어

- galerkin: **얇거나 가는 부품의 선형 좌굴을 하중계수를 찾고도 거절하는 일이 없어졌습니다.** `solve_linear_buckling_3d`는 잔차가 1e-6을 넘는 쌍을 가까운 하중계수 묶음마다 옮긴 역반복 한 걸음으로 다듬고, 같은 1e-6으로 판단합니다. 전에는 거절되던 강철 판 40 × 100 × 1 mm와 40 × 200 × 2 mm, CAD 메시의 40 × 100 × 0.5 mm 판, 10 × 10 × 1500 mm 기둥이 이제 풀리며, 이미 한도 안에 있던 부품은 같은 수를 냅니다. 두께가 길이의 약 100분의 1보다 얇으면 반올림만으로 한도를 넘어 거절은 그대로입니다. [3D 고체의 선형 좌굴](packages/galerkin/buckling3d.md)을 보십시오.
