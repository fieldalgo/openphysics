# Changed

## English

- `simcase`: **`solve_electric3d` finds the conducting sub-mesh's exterior faces with array operations instead of a loop per face.** The faces, their winding and their order are unchanged, so electric, Joule and coupled Joule records are byte-identical. A transient coupled Joule run that solves the electric part at every iterate spent most of its time there: a 3-interval run on two meshes took 82.6 s before and 5.3 s after. See [`solve_electric3d`](docs/packages/simcase/thermal_steady3d.md#on-an-existing-mesh).

## 한국어

- `simcase`: **`solve_electric3d`가 도체 부분 메시의 바깥 면을 면마다 도는 반복 대신 배열 연산으로 찾습니다.** 면, 감는 방향, 순서는 그대로여서 전기, 줄 발열, 결합 줄 발열 기록은 바이트까지 같습니다. 반복마다 전기 부분을 푸는 과도 결합 줄 발열 실행은 시간 대부분을 여기에 썼습니다. 메시 두 개에서 구간 3개인 실행이 82.6 s에서 5.3 s가 되었습니다. [`solve_electric3d`](packages/simcase/thermal_steady3d.md#이미-있는-메시에서)를 보세요.
