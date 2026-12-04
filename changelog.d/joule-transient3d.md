# Added

## English

- `simcase`: **`joule.transient3d`, transient Joule heating with σ(T) on a `3d` geometry component** (format 0.3).
  - **Inputs.** On the routes, boundary names and electric keys of `joule.steady3d` it takes `study.time` (at most 200 times), a uniform `initial_temperature`, `volumetric_heat_capacity` per material, and a constant or `linear_resistivity` `electrical_conductivity` per material. The material record's model is now read by `joule.temperature2d` and `joule.transient3d`; the other kinds refuse it with words that name both. It also takes an optional `electric_potential_window` and `joule.temperature2d`'s `iteration` block.
  - **Solve.** Each interval is solved implicitly with `galerkin.solve_transient_joule_heat_3d`: undamped Picard by default (`relaxation_factor` 1), and one pass per interval when no conductivity depends on temperature.
  - **Result.** `joule.transient3d-result-v1` (layout `joule3d-p1-node-tet-regions-history-v1`) carries:
    - the heat history under `thermal.transient3d`'s keys and shapes;
    - per interval, the current per terminal and the supplied and Joule power;
    - the resistance on the on intervals, and none when the potentials are equal (`I-NO-CURRENT`);
    - the iteration counts, the model record with units, and the energy totals, whose residual sums the interval increments.
    `fields.npz` is written interval by interval.
  - **Refused by name.**
    - Before any solve: a history above 2e6 interval values (`E-MESH-ESTIMATE`); an `iteration_limit` outside 1 to 1000 or a `relaxation_factor` outside 0.01 to 1 (`E-DOMAIN`), so a run does at most 199 intervals × 1000 passes.
    - An exhausted iteration limit (`E-LOOP-DIVERGED`, advising a lower `relaxation_factor`).
    - A model temperature leaving its `valid.temperature` (`E-OUTSIDE-VALID`), and an open valid bound (`E-VALUE-FORM`, in `joule.temperature2d` too, where it was a `TypeError`).
    - A natural condition on faces a fixed temperature holds.
    - Two names on the same or overlapping faces.
    - A solve that cannot use the document's values, as the 3D heat kinds refuse it (`E-DOMAIN` or `E-CONTRACT` at the physics entry), and a temperature at or below 0 K inside the solve (`E-TEMPERATURE-NONPOSITIVE` at `study.time`).
  - **Checked.**
    - JH7: an insulated σ(T) bar against θ + βθ²/2 = P₀t/(C·Vol), with errors 2.96e-2, 1.51e-2 and 7.59e-3 K at 8, 16 and 32 intervals.
    - A σ(T) bar held at 300 K at one end against an independent 1D backward-Euler reference: 3.9e-3, 9.8e-4 and 2.6e-4 of the rise at h = 0.025, 0.0125 and 0.00625 m (order 1.99, 1.94).
    - The kind against galerkin called directly, bit for bit, on the extrude and builder routes.

  [Transient Joule heating in 3D](docs/packages/simcase/joule_transient3d.md).

## 한국어

- `simcase`: **`3d` 형상 구성 요소의 σ(T) 과도 Joule 가열 `joule.transient3d`**(형식 0.3).
  - **입력.** `joule.steady3d`의 경로, 경계 이름, 전기 키에 더해 `study.time`(시간 200개까지), 균일한 `initial_temperature`, 재료마다 `volumetric_heat_capacity`, 재료마다 상수 또는 `linear_resistivity` `electrical_conductivity`를 받습니다. 재료 기록의 모델은 이제 `joule.temperature2d`와 `joule.transient3d`가 읽으며, 다른 종류는 둘을 모두 밝히는 문구로 거부합니다. 선택 `electric_potential_window`와 `joule.temperature2d`의 `iteration` 블록도 받습니다.
  - **풀이.** 구간마다 `galerkin.solve_transient_joule_heat_3d`로 음함수 풀이합니다. 기본은 완화 없는 Picard(`relaxation_factor` 1)이며, 전도도가 온도에 의존하지 않으면 구간마다 한 번만 풉니다.
  - **결과.** `joule.transient3d-result-v1`(배치 `joule3d-p1-node-tet-regions-history-v1`)은 다음을 담습니다:
    - `thermal.transient3d`의 키와 모양으로 된 열 이력;
    - 구간마다 단자 전류, 공급 전력과 Joule 전력;
    - 켜진 구간의 저항(전위가 같으면 없음, `I-NO-CURRENT`);
    - 반복 횟수, 단위가 있는 모델 기록, 그리고 구간 증분을 합한 잔차를 가진 에너지 합계.
    `fields.npz`는 구간마다 씁니다.
  - **이름을 밝혀 거부.**
    - 풀기 전: 이력이 2e6개를 넘을 때(`E-MESH-ESTIMATE`), `iteration_limit`이 1부터 1000 밖이거나 `relaxation_factor`가 0.01부터 1 밖일 때(`E-DOMAIN`). 그래서 실행은 많아야 구간 199개 × 1000회를 풉니다.
    - 반복 한도 소진(`E-LOOP-DIVERGED`, 더 작은 `relaxation_factor`를 권함).
    - `valid.temperature`를 벗어나는 모델 온도(`E-OUTSIDE-VALID`), 그리고 열린 유효 한계(`E-VALUE-FORM`). 후자는 `TypeError`였던 `joule.temperature2d`에서도 거부합니다.
    - 고정 온도가 잡은 면의 자연 조건.
    - 같거나 겹치는 면의 이름 둘.
    - 문서의 값을 쓸 수 없는 풀이는 3D 열 종류처럼(물리 항목에서 `E-DOMAIN` 또는 `E-CONTRACT`), 풀이 안에서 0 K 이하가 되는 온도는 `study.time`에서 `E-TEMPERATURE-NONPOSITIVE`로 거부합니다.
  - **검사.**
    - JH7: 단열 σ(T) 막대를 θ + βθ²/2 = P₀t/(C·Vol)와 비교해, 구간 8, 16, 32개에서 오차 2.96e-2, 1.51e-2, 7.59e-3 K.
    - 한 끝을 300 K로 둔 σ(T) 막대를 독립 1D 후진 오일러 기준해와 비교해, h = 0.025, 0.0125, 0.00625 m에서 상승의 3.9e-3, 9.8e-4, 2.6e-4(차수 1.99, 1.94).
    - galerkin을 직접 부른 결과와 extrude, builder 경로에서 비트 단위로 같음.

  [3D 과도 Joule 가열](packages/simcase/joule_transient3d.md).
