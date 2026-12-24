# Changed

## English

- `galerkin`: **large semiconductor solves factor about twice as fast.** From 12,000 unknowns on, `solve_drift_diffusion` eliminates along a nested dissection of the mesh, made once per device. The potentials differ from before by rounding (at most 1.4e-13 of the largest step in the shipped MOS capacitor); smaller devices keep the same bits. In strong inversion (a MOS gate at 4 V or more) they can differ by as much as Newton's stopping rule allows: 2e-8 in the potential and 2e-7 in the hole density in a review's runs.

## 한국어

- `galerkin`: **큰 반도체 문제를 약 두 배 빨리 분해합니다.** 미지수가 12,000개부터는 `solve_drift_diffusion`이 소자마다 한 번 만든 메시의 중첩 분할 순서로 소거합니다. 전위는 반올림만큼 달라집니다(배포된 MOS 커패시터에서 가장 큰 걸음의 1.4e-13 이하). 작은 소자는 비트까지 같습니다. 강한 반전에서는(MOS의 게이트 4 V 이상) 뉴턴의 멈춤 기준만큼 다를 수 있습니다. 검토에서 잰 값은 전위 2e-8, 정공 농도 2e-7입니다.
