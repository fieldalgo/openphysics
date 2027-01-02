# Changed

## English

- A sweep of a multiphysics document with a part that a fluid cools uses the factor of its heat matrix again at the next point while that matrix is the same byte for byte, as it is when a voltage or an inlet temperature is swept. Every point's files are byte for byte those of the point solved alone. One factor is held, of at most 2 GiB, and it is let go before a flow is solved again. In the cooled busbar with elements of 0.3 mm (81,963 unknowns in the heat) a further point took 17 to 18 s in place of 28 s. See [sweeps](docs/packages/simcase/multiphysics_document.md#sweeps-one-value-several-points).
- The heat solve of a multiphysics document no longer swaps the process-wide warning filters while it runs, so solves in several threads keep each other's warnings apart.

## 한국어

- 유체가 식히는 부품이 있는 다물리 문서의 sweep이, 열 행렬이 바이트까지 같은 동안 그 분해를 다음 지점에서 다시 씁니다. 전압이나 입구 온도를 바꿀 때가 그렇습니다. 지점마다의 파일은 그 지점을 따로 푼 것과 바이트까지 같습니다. 분해는 하나만, 2 GiB까지만 쥐고, 유동을 다시 풀기 전에 놓습니다. 요소가 0.3 mm인 냉각 모선(열 미지수 81,963개)에서 둘째부터 한 지점이 28초 대신 17–18초 걸렸습니다. [sweep](packages/simcase/multiphysics_document.md#sweep-값-하나-여러-지점)을 보십시오.
- 다물리 문서의 열 풀이가 도는 동안 프로세스 전체의 경고 거르개를 바꾸지 않습니다. 그래서 여러 스레드의 풀이가 서로의 경고를 섞지 않습니다.
