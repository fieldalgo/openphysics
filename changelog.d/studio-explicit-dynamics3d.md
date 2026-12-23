# Added

## English

- Studio: the 3D view runs **explicit dynamics** (`mechanics.explicit_dynamics3d`).
  - **Setup.** Add Explicit dynamics, then the material and model, supports, prescribed displacements and velocities with constant, sine or table drives, initial values by region, tractions and body force with factor drives, damping, rigid planes and spheres, κ, the step and the safety factor, and the output times, all on screen.
  - **Cost before the run.** The kind's own estimate (the stable step, the steps, the element-steps), shown before Run when the mesh is kept and after the mesh step otherwise. Studio runs up to 200,000,000 element-steps and refuses a larger run before its solve starts, with an end time and an element size that would fit.
  - **Results.** A slider over every output time (an interpolated output is marked); |u|, |v|, their components and the contact force on the deformed surface at true scale unless another scale is chosen; the energy ledger, the balance error, the contact force and the smallest gap over every output; the impulse; `history.csv`.
  - **Warnings.** The kind's energy-balance and penetration warnings, with the kind's contact-step-limit advice in a contact run; a run that stops keeps nothing and says where it stopped.
  - **Record.** `mechanics-explicit-dynamics3d-run-v1` keeps every output time and up to 101 instants within 16 MiB, with "M of S times kept"; run maxima come from every output.
  - **A slider redraw at the 16 MiB cap** took a median 143 ms against the registered 100 ms; the surface now colours each position once, with the same pixels, and the median is 94 ms. The cap is unchanged. [Studio: explicit dynamics](docs/packages/simcase/studio_3d.md#explicit-dynamics).

## 한국어

- Studio: 3D 보기가 **양해법 동역학**(`mechanics.explicit_dynamics3d`)을 실행합니다.
  - **설정.** 양해법 동역학 추가 뒤 재료와 모델, 지지, 상수·사인·표 구동을 곁들인 지정 변위와 속도, 영역별 초기값, 계수 구동을 곁들인 표면력과 체적력, 감쇠, 강체 평면과 구, κ, 시간 간격과 안전 계수, 출력 시각을 모두 화면에서 정합니다.
  - **실행 전 비용.** 이 종류 자신의 추정(안정 시간 간격, 단계 수, 요소-단계 수)을, 메시가 남아 있으면 Run 전에, 아니면 메시 단계 뒤에 보여 줍니다. Studio는 요소-단계 200,000,000까지 실행하며, 더 큰 실행은 풀이를 시작하기 전에 들어맞을 끝 시각과 요소 크기와 함께 거부합니다.
  - **결과.** 모든 출력 시각을 지나는 슬라이더(보간한 출력은 표시), 다른 배율을 고르지 않으면 실제 크기로 변형한 표면 위의 |u|, |v|, 그 성분, 접촉력, 모든 출력에 걸친 에너지 장부·수지 오차·접촉력·최소 간극, 충격량, `history.csv`.
  - **경고.** 이 종류의 에너지 수지와 침투 경고, 접촉 실행에서는 접촉 간격 상한 조언을 곁들입니다. 멈춘 실행은 아무것도 남기지 않고 멈춘 곳을 말합니다.
  - **기록.** `mechanics-explicit-dynamics3d-run-v1`은 모든 출력 시각과 16 MiB 안의 순간을 101개까지 남기며 "M of S times kept"라고 말합니다. 실행 최댓값은 모든 출력에서 가져옵니다.
  - **16 MiB 상한에서 슬라이더 다시 그리기**의 중앙값은 등록한 100 ms에 대해 143 ms였습니다. 이제 표면은 위치마다 색을 한 번 매기고 픽셀은 같으며, 중앙값은 94 ms입니다. 상한은 바꾸지 않습니다. [Studio: 양해법 동역학](packages/simcase/studio_3d.md#양해법-동역학).
