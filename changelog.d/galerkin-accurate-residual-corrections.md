# Changed

## English

- `galerkin`: **the 3D elastic iteration takes up to three more corrections from a residual computed as if in twice the working precision when its three ordinary corrections do not meet the test.** Each product of the operator is split exactly (Dekker) and each row summed by Sum2, using double operations only in a fixed order, so the result is the same on every platform. The test (`1e-10` of the largest unknown) and the residual check are unchanged. On stiff second-order systems the ordinary corrections stalled at the rounding of the working-precision residual, between 1e-10 and 4e-9, and the factorization that then followed was no more accurate than the iteration it replaced. Measured: a 67,350-unknown chip, a 102,434-unknown curved chip and a 34,596-unknown package that were factored before are now iterated, with less memory (861 instead of 1,553 MB, 1,355 instead of 2,597 MB, and 562 instead of 845 MB), and they end at the exact solution of the assembled system. A result an ordinary correction accepts is unchanged, bit for bit; the steady heat solve takes no such correction.

## 한국어

- `galerkin`: **3D 탄성 반복법은 보통 보정 세 번이 검사를 통과하지 못하면, 작업 정밀도의 두 배로 계산한 것과 같은 잔차로 보정을 세 번까지 더 합니다.** 연산자의 곱마다 정확히 나누고(Dekker) 행마다 Sum2로 더합니다. 배정밀도 연산만 정해진 순서로 쓰므로 어느 플랫폼에서나 결과가 같습니다. 검사(가장 큰 미지수의 `1e-10`)와 잔차 점검은 그대로입니다. 뻣뻣한 2차 계에서는 보통 보정이 작업 정밀도 잔차의 반올림, 1e-10~4e-9에서 멈췄고, 그 뒤를 이은 분해도 대신한 반복보다 정확하지 않았습니다. 측정: 전에는 분해하던 미지수 67,350개의 칩, 102,434개의 휘어진 칩, 34,596개의 패키지를 이제 반복으로 풀며, 메모리를 덜 쓰고(1,553 대신 861 MB, 2,597 대신 1,355 MB, 845 대신 562 MB) 조립한 계의 정확한 해에서 끝납니다. 보통 보정이 받아들인 결과는 비트 하나까지 그대로이고, 정상 열 풀이는 이런 보정을 하지 않습니다.
