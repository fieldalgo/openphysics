# Changed

## English

- `galerkin`: the phase-field fracture page records G13 (post hoc). A surfing crack is held, unloaded and reloaded,
  then moved on. Damage changes by at most 3.1e-11 over those steps, and the reaction is proportional to the load
  within 9.6e-12. Beyond the reload, the tip and fracture energy match a monotonic run. The study script gains the
  case, and the test helper's zero-load start also holds a far node, so the support check passes.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: 상장 파괴 페이지에 G13(사후)을 기록합니다. 서핑 균열을 유지하고 하중을 내렸다 다시 올린 뒤 옮깁니다. 그 단계들에서
  손상 변화는 3.1e-11 이하이고, 반력은 하중에 9.6e-12 이내로 비례합니다. 재하중 뒤 끝과 파괴 에너지는 단조 실행과 같습니다.
  연구 스크립트에 이 경우가 더해지고, 시험 도우미의 무하중 시작은 먼 절점도 잡아 지지 검사를 통과합니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md).
