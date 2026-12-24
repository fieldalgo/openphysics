# Changed

## English

- `galerkin`: **the stiffness of plates, shells and laminates, the finite-strain plasticity update and the viscoelastic step are assembled by matrix products.** The plasticity update takes a third of the time, and the documents of laminate damage spend 2 s instead of 82 s of their tests in the shell's stiffness. The entries differ from before by rounding (7e-16 of the largest).

## 한국어

- `galerkin`: **판, 셸, 적층의 강성과 유한 변형 소성의 갱신, 점탄성의 시간 걸음을 행렬곱으로 계산합니다.** 소성 갱신은 시간이 3분의 1이 되고, 적층 손상 문서의 시험은 셸의 강성에 82초 대신 2초를 씁니다. 값은 반올림만큼(가장 큰 값의 7e-16) 달라집니다.
