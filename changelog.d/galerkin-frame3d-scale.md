# Fixed

## English

- `galerkin.frame3d`: the mechanism test no longer depends on the unit of length. It compared unscaled pivots whose unknowns mix m and rad, so small frames (a 1 mm cantilever of 100 members, a 0.1 mm one of a single member) were refused as mechanisms, and large ones could pass a true mechanism. The free stiffness is now Jacobi-scaled before the test and the factorization; the static, modal and buckling solves use the scaled matrices, and a static solve is refined with a compensated (twice working precision) residual. A mechanism on the sparse path is named with a shift-invert eigensolve instead of a dense one. [3D frames](docs/packages/galerkin/frame3d.md#inputs-and-outputs).

## 한국어

- `galerkin.frame3d`: 기구 판정이 더는 길이 단위에 의존하지 않습니다. 이전에는 m와 rad가 섞인 미지수의 척도화하지 않은 피벗을 비교해서, 작은 골조(부재 100개의 1 mm 외팔보, 부재 하나의 0.1 mm 외팔보)를 기구로 거부했고 큰 골조에서는 실제 기구를 통과시킬 수 있었습니다. 이제 판정과 인수분해 전에 자유 강성을 Jacobi 척도화합니다. 정적·고유진동·좌굴 풀이도 척도화한 행렬을 쓰고, 정적 풀이는 보상 잔차(작업 정밀도의 두 배)로 다듬습니다. 희소 경로의 기구는 조밀 고유해 대신 shift-invert 고유해로 밝힙니다. [3D 골조](packages/galerkin/frame3d.md#입력과-출력).
