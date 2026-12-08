- Changed: nonlinear magnetostatics Newton (P1 and P2) also stops when every free residual entry is
  within the rounding floor (`8 eps` times the sum of the absolute terms of that entry), without
  looking at the correction; near the floor the line search takes a full step whose energy change is
  within rounding only if it lands within that floor. An iterate that meets the `1e-10` criteria above
  the floor is followed by up to 3 more iterates, and the first within the floor is returned;
  otherwise the result is unchanged.
- 변경: 비선형 정자기 Newton(P1, P2)은 모든 자유 잔차 성분이 반올림 바닥(그 성분 항 절댓값 합의
  `8 eps`배) 안에 들면 보정을 보지 않고도 멈춥니다. 바닥 근처에서 선 탐색은 에너지 변화가 반올림
  안인 전체 걸음을 그 걸음이 바닥 안에 들 때만 받습니다. `1e-10` 기준을 바닥 위에서 만족한 반복
  뒤에는 최대 3번 더 반복해 바닥 안의 첫 반복을 반환하고, 없으면 결과는 바뀌지 않습니다.
