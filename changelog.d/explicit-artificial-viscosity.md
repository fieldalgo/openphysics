# Added

## English

- `simcase`: **`artificial_viscosity` in `mechanics.explicit_dynamics3d` documents**, off unless given: the engine's linear and quadratic bulk viscosity factors (defaults 0.06 and 1.2). A document without the key gives the same arrays and `history.csv`, bit for bit. The cost before the run counts the smaller stable step, `history.csv` gains `viscous_dissipated_energy_J`, and Studio has a field for it.
- `simcase`: **`maximum_velocity_note`** in the summary says, for an impact, a motion that starts at full speed or a sudden traction, that the front of a velocity step rings: in elastic bars the largest speed was up to 53 % above the exact one at any element size, and the mean behind the front within 5 % in 30 of 32 bars. The words of `W-EXPLICIT-PLASTIC-SHOCK` name the key. [Step fronts ring](docs/packages/simcase/mechanics_explicit3d.md#step-fronts-ring).

## 한국어

- `simcase`: **`mechanics.explicit_dynamics3d` 문서의 `artificial_viscosity`**, 주지 않으면 꺼짐: 엔진의 선형·2차 체적 점성 계수(기본값 0.06과 1.2). 이 키가 없는 문서의 배열과 `history.csv`는 비트까지 같습니다. 실행 전 비용은 줄어든 안정 시간 간격을 세고, `history.csv`에 `viscous_dissipated_energy_J`가 더해지며, Studio에도 칸이 있습니다.
- `simcase`: 충돌, 처음부터 제 속도인 운동, 갑작스러운 표면력이 있으면 요약의 **`maximum_velocity_note`**가 속도 계단의 앞면이 떨린다고 말합니다. 탄성 봉에서 가장 큰 속도는 요소 크기와 상관없이 정확한 값보다 최대 53 % 컸고, 앞면 뒤의 평균은 봉 32개 중 30개에서 5 % 안이었습니다. `W-EXPLICIT-PLASTIC-SHOCK`의 말에도 이 키의 이름이 나옵니다. [계단의 앞면은 떨립니다](packages/simcase/mechanics_explicit3d.md#계단의-앞면은-떨립니다).
