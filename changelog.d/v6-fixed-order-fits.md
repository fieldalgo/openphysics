# Changed

## English

- Tests: **V6 (strip over a substrate, mesh convergence) fits five levels with the order fixed instead of extrapolating three with a free order.** At a fixed element length, meshes of the same density differ in the TE-like loss by a standard deviation of 0.049, 0.015 and 0.006 dB/cm at × 0.7, 0.5 and 0.35. The three-point extrapolation fitted its order to that noise: p came out 1.65 on one mesh, 0.22 on another (× 0.35 then 10.25 % from the limit) and undefined on a third. A smooth limit plus that noise passed the old gates in only 58 to 89 % of draws. V6 now solves × 0.7, 0.6, 0.5, 0.42 and 0.35. For p = 1 and p = 2, × 0.35 must lie within the unchanged 2 % of the least-squares limit for both modes. The TE-like loss must fall toward the p = 1 limit. Measured TE-like gaps: +1.40 to +1.68 % (p = 1) and +0.33 to +0.48 % (p = 2), a thin margin under p = 1. The test takes about twice as long (about 35 minutes on one core). Changed after the result.

## 한국어

- 시험: **V6(기판 위 스트립, 메시 수렴)이 자유 차수로 세 수준을 외삽하는 대신 차수를 고정해 다섯 수준을 적합합니다.** 요소 길이를 고정해도 같은 밀도의 메시끼리 TE-like 손실이 × 0.7, 0.5, 0.35에서 표준편차 0.049, 0.015, 0.006 dB/cm씩 다릅니다. 세 점 외삽은 차수를 이 잡음에 맞췄습니다. p가 한 메시에서 1.65, 다른 메시에서 0.22(이때 × 0.35는 극한과 10.25 % 차이)로 나왔고, 세 번째에서는 정해지지 않았습니다. 매끈한 극한에 이 잡음을 더하면 이전 게이트를 58–89 %만 통과했습니다. 이제 V6는 × 0.7, 0.6, 0.5, 0.42, 0.35를 풉니다. p = 1과 p = 2 각각에 대해, 두 모드 모두 × 0.35가 최소제곱 극한의 그대로인 2 % 안에 있어야 합니다. TE-like 손실은 p = 1 극한 쪽으로 줄어야 합니다. 측정한 TE-like 차이는 +1.40–+1.68 %(p = 1)와 +0.33–+0.48 %(p = 2)이며, p = 1에서는 여유가 얇습니다. 시험 시간은 약 두 배(한 코어에서 약 35분)입니다. 결과를 본 뒤 바꾼 기준입니다.
