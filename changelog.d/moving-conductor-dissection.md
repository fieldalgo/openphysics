# Changed

## English

- The steady solve of a moving 3D conductor (`em.moving_conductor3d`, `solve_eddy_current_3d` with `motion` at `angular_frequency=0`) factors a large mesh in a nested-dissection order, and no longer holds a matrix of every pair of a conductor's nodes. The falling magnet example takes 48 s and 2.8 GB in place of 341 s and 10.9 GB. On 18 other problems the factor took 0.04 to 0.38 of the time where that was above a second. Answers change by rounding: the fields by at most 1e-9 of their largest value, and the net force of a body that symmetry leaves almost without one by up to 1e-5 of that small force. A system that fails the checks of the new factor, as two did far above a Péclet number of 1, is factored as before after it and takes up to 1.7 times as long. Small, thin and slender meshes, `angular_frequency > 0` and a solve without motion give the same bytes as before. See [moving conductors](docs/packages/galerkin/eddy_current_3d.md#moving-conductors).

## 한국어

- 움직이는 3D 도체의 정상 상태 풀이(`em.moving_conductor3d`, `angular_frequency=0`에서 `motion`을 준 `solve_eddy_current_3d`)가 큰 메시를 중첩 분할 순서로 분해하고, 도체 절점의 모든 쌍을 담는 행렬을 더는 쥐지 않습니다. 떨어지는 자석 예제가 341초와 10.9 GB 대신 48초와 2.8 GB를 씁니다. 다른 문제 18개에서, 분해가 1초를 넘던 것은 전의 0.04–0.38배가 걸렸습니다. 답은 반올림만큼 바뀝니다. 장은 가장 큰 값의 1e-9 이하이고, 대칭 때문에 알짜 힘이 거의 없는 몸에서는 그 작은 힘의 1e-5까지입니다. 새 분해가 점검을 통과하지 못하면(Péclet 수가 1을 한참 넘는 두 문제가 그랬습니다) 전처럼 다시 분해하며 1.7배까지 걸립니다. 작거나 얇거나 가는 메시, `angular_frequency > 0`, 운동이 없는 풀이는 전과 바이트까지 같습니다. [움직이는 도체](packages/galerkin/eddy_current_3d.md#움직이는-도체)를 보십시오.
