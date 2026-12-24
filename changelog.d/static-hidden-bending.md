# Added

## English

- `simcase`: **`W-P1-LOCKING` sees a bending that a pull hides.** A strip pulled with 60 MPa and bent with 1 MPa on two linear cells bends 45 % too little, and its run was silent, because the pull holds nearly all the energy. Static documents of triangles and tetrahedra now also judge the energy without the even strain: bendings under a pull, weak sections, notches, thin parts beside thick ones. Answers are unchanged, and no shipped example gets a new warning; Studio's first structure model does, rightly: it is 9 % off. [Rule and what was measured](docs/packages/galerkin/stress_recovery.md#in-documents).

## 한국어

- `simcase`: **`W-P1-LOCKING`이 당김에 가려진 굽힘을 봅니다.** 선형 셀이 둘인 띠를 60 MPa로 당기며 1 MPa로 굽히면 45 % 덜 굽는데도 조용했습니다. 당김이 에너지를 거의 다 가졌기 때문입니다. 이제 삼각형과 사면체의 정적 문서는 고른 변형을 뺀 에너지로도 판단합니다. 당기며 굽히는 막대, 약한 단면, 홈, 두꺼운 부분에 붙은 얇은 부분이 해당합니다. 답은 그대로이고, 배포 예제에 새 경고는 없습니다. Studio의 첫 구조 모델에는 나는데, 9 % 틀려 있으므로 맞습니다. [규칙과 잰 값](packages/galerkin/stress_recovery.md#문서에서).
