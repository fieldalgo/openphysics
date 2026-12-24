# Fixed

## English

- `simcase`: **a first step too short for the mesh is warned about.** When the diffusion length sqrt(D t) lies inside the first cells at an electrode, the current is made wrong by the mesh. A Cottrell step on a 0.05 mm mesh in 2 ms steps was up to 2.6 times too large, and the full step and its halves see the same error, so the step-doubling estimate stayed near zero. `W-LAYER-UNRESOLVED` now marks each study time at which an electrode's cells are larger than sqrt(D_min t) while a species of its reaction has changed there by more than 3 %. It names t* = h²/D_min, before which the currents are not resolved, and costs no extra solve. Validation, registered before the runs:
  - c = 1 and F = 3 % were chosen on development cases after the registered fallback came out empty;
  - the held-out runs above 5 % warn, apart from a Nernst–Planck cell whose registered reference cuts its ohmic resistance (registered, not met; post hoc its mesh error is below 0.2 %);
  - the quiet held-out runs and the shipped examples are silent.

  [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md#results).

## 한국어

- `simcase`: **메시에 비해 너무 짧은 첫 단계에 경고를 냅니다.** 확산 길이 sqrt(D t)가 전극의 첫 셀 안에 있으면 전류는 메시 때문에 틀립니다. 0.05 mm 메시에서 2 ms 단계로 푼 Cottrell 계단은 2.6배까지 컸습니다. 전체 단계와 반 단계가 같은 오차를 보므로 단계 배가 추정은 0 가까이 머물렀습니다. 이제 `W-LAYER-UNRESOLVED`가, 전극의 셀이 sqrt(D_min t)보다 크면서 반응의 화학종이 그곳에서 3 %보다 더 변한 해석 시각마다 이를 표시합니다. 그 이전의 전류가 분해되지 않는 t* = h²/D_min을 적고, 풀이를 더 하지 않습니다. 검증은 실행 전에 등록했습니다:
  - 등록한 대안이 비어 있게 나온 뒤 개발 사례로 c = 1, F = 3 %를 골랐습니다;
  - 5 %를 넘는 보류 실행은 경고합니다. 예외는 등록한 기준이 옴 저항까지 자른 Nernst–Planck 셀 하나입니다(registered, not met; 사후로 그 메시 오차는 0.2 % 아래);
  - 조용한 보류 실행과 배포 예제는 조용합니다.

  [2D 전기화학](packages/simcase/electrochemistry2d.md#결과).
