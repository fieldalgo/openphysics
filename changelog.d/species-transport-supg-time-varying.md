# Fixed

## English

- galerkin: **TR-BDF2 with SUPG is second order and closes its step balance for a velocity that varies in time.** `solve_species_transport` holds the SUPG weight (τ and the weighting velocity) for both stages and the mass matrix of each step. Before, the mass matrix followed each stage's time: the scheme was first order (orders 1.87, 1.49, 0.98, 1.03 in the review's case), and the step balance closed only to 1e-5 to 7e-4. The weight takes the velocity at the middle of the step: the balance closes to about 1e-14, and orders are about 2 also for a strongly varying velocity (u = 0.6 + 0.5 sin 6t: 1.90 to 2.06; at the step's start it gave 1.33 to 1.48).

## 한국어

- galerkin: **시간에 따라 변하는 속도에서 SUPG를 쓴 TR-BDF2가 2차이고 스텝 수지가 닫힙니다.** `solve_species_transport`는 SUPG 가중(τ와 가중 속도)을 스텝마다 고정해 두 단계와 질량 행렬에 씁니다. 전에는 질량 행렬이 각 단계의 시각을 따라, 기법이 1차였고(검토 사례에서 차수 1.87, 1.49, 0.98, 1.03) 스텝 수지가 1e-5~7e-4까지만 닫혔습니다. 가중은 스텝 가운데 시각의 속도를 씁니다. 수지는 약 1e-14까지 닫히고, 크게 변하는 속도에서도 차수가 약 2입니다(u = 0.6 + 0.5 sin 6t에서 1.90~2.06. 스텝 시작 값으로는 1.33~1.48).
