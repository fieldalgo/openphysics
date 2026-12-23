# Fixed

## English

- galerkin: **TR-BDF2 with SUPG closes its step balance for a velocity that varies in time.** `solve_species_transport` holds the SUPG weight (τ and the weighting velocity) at each step's start for both stages and the mass matrix. Before, the mass matrix followed each stage's time: the scheme was first order (orders 1.87, 1.49, 0.98, 1.03 in the review's case), and the step balance closed only to 1e-5 to 7e-4. Now the balance closes to about 1e-14 and a slowly varying velocity gives orders about 2; a strongly varying one (u = 0.6 + 0.5 sin 6t) still gives 1.33 to 1.48.

## 한국어

- galerkin: **시간에 따라 변하는 속도에서 SUPG를 쓴 TR-BDF2의 스텝 수지가 닫힙니다.** `solve_species_transport`는 SUPG 가중(τ와 가중 속도)을 스텝마다 시작 시점의 값으로 고정해 두 단계와 질량 행렬에 씁니다. 전에는 질량 행렬이 각 단계의 시각을 따라, 기법이 1차였고(검토 사례에서 차수 1.87, 1.49, 0.98, 1.03) 스텝 수지가 1e-5~7e-4까지만 닫혔습니다. 이제 수지는 약 1e-14까지 닫히고, 천천히 변하는 속도에서는 차수가 약 2입니다. 크게 변하는 속도(u = 0.6 + 0.5 sin 6t)에서는 여전히 1.33~1.48입니다.
