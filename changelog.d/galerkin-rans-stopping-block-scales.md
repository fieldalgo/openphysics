# Fixed

## English

- `galerkin`: **the RANS stopping test measures each block of equations in its own units.** `solve_rans_spalart_allmaras_2d` compared the momentum and continuity rows against one scale although their units differ: on the laminar air plate in mm-tonne-s the iteration stopped after 3 steps with c_f 34 times too large and no warning. The momentum, continuity and ν̃ blocks are now each measured against their own largest term (the continuity rows against ∫ q |u| (tr G)^½, which does not vanish in a developed flow), and the laminar plate gives the same steps and c_f in SI, mm-tonne-s and mm-kg-s. The turbulent plate M1 takes the same 26 steps to the same c_f, and the unit-invariance checks are unchanged. [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **RANS 멈춤 판정이 방정식의 각 블록을 제 단위로 잽니다.** `solve_rans_spalart_allmaras_2d`는 단위가 다른 운동량과 연속식 행을 한 척도에 견줬습니다. 그래서 mm-tonne-s의 층류 공기 평판에서 반복이 3단계 만에 멈췄고, c_f가 34배 컸으며 경고도 없었습니다. 이제 운동량, 연속식, ν̃ 블록을 각자 자기 가장 큰 항에 견줍니다(연속식 행은 발달 유동에서도 0이 되지 않는 ∫ q |u| (tr G)^½에). 층류 평판은 SI, mm-tonne-s, mm-kg-s에서 단계 수와 c_f가 같습니다. 난류 평판 M1은 같은 26단계로 같은 c_f에 이르고, 단위 불변 검사도 그대로입니다. [2D RANS](packages/galerkin/rans.md).
