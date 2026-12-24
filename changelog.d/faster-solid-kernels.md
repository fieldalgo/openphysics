# Changed

## English

- `galerkin`: **the stiffness of plates, shells and laminates and the viscoelastic step are assembled by matrix products.** The documents of laminate damage spend 2 s instead of 82 s of their tests in the shell's stiffness. The entries differ from before by rounding (4e-16 of the largest). Where two triangles tie, as at mirrored places, the one named as the weakest can change.

## 한국어

- `galerkin`: **판, 셸, 적층의 강성과 점탄성의 시간 걸음을 행렬곱으로 계산합니다.** 적층 손상 문서의 시험은 셸의 강성에 82초 대신 2초를 씁니다. 값은 반올림만큼(가장 큰 값의 4e-16) 달라집니다. 거울 대칭인 자리처럼 두 삼각형의 값이 같으면, 가장 약하다고 부르는 삼각형이 바뀔 수 있습니다.
