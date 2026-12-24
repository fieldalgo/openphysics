# Fixed

## English

- `galerkin`: **a transient buoyant flow run whose fluid nothing drives converges.** In `galerkin.transient_buoyant_flow`, a fluid with g = 0 or beta = 0 (and no initial or prescribed velocity) had no velocity scale for the rounding floor of its momentum and continuity rows, whose terms are zero; once a coupled solve left 1e-34 m/s there, the residual was measured against its own rounding and the step was refused (a 4 mm liquid layer between two solid slabs, one face stepped from 300 to 310 K: at step 6). The run's velocity scale is then the viscous velocity max nu / L over the fluid's extent: every step converges (one solve each over the first 8 steps, at most 4 over 200), the liquid at 1e-25 m/s or less. Other runs are bit-identical. [Transient buoyant flow in 2D](docs/packages/galerkin/transient_buoyant_flow.md).

## 한국어

- `galerkin`: **유체를 움직이는 것이 없는 과도 부력 유동 풀이가 수렴합니다.** `galerkin.transient_buoyant_flow`에서 g = 0 또는 beta = 0인 유체(초기·지정 속도도 없음)는 항이 0인 운동량 행과 연속 행의 반올림 하한에 쓸 속도 척도가 없었습니다; 결합 풀이가 거기에 1e-34 m/s를 남기면 잔차를 그 자신의 반올림과 견주어 단계가 거부되었습니다(두 고체 판 사이 4 mm 액체 층, 한 면을 300 K에서 310 K로 올림: 6단계). 이제 그때 풀이의 속도 척도는 유체 길이에 대한 점성 속도 max nu / L이며, 모든 단계가 수렴하고(처음 8단계는 한 번씩, 200단계 동안 많아야 4번) 액체는 1e-25 m/s 이하입니다. 다른 풀이는 비트 단위로 같습니다. [2D 과도 부력 유동](packages/galerkin/transient_buoyant_flow.md).
