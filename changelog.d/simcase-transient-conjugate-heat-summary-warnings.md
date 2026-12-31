# Fixed

## English

- `simcase`: **a transient conjugate heat summary lists the engine's warnings too.** `summary()["warnings"]` held the kind's own notes only, so an excursion of the temperature (`W-TEMPERATURE-EXCURSION`) was in the diagnostics but not in the list. It now gives every warning the run recorded, and `acknowledged_warnings` those that `accept` acknowledges. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#results).

## 한국어

- `simcase`: **과도 공액 열전달 요약이 엔진의 경고도 나열합니다.** `summary()["warnings"]`에는 이 종류의 알림만 있어서, 온도의 이탈(`W-TEMPERATURE-EXCURSION`)이 진단에는 있으나 목록에는 없었습니다. 이제 실행이 기록한 모든 경고를 주고, `accept`가 인정한 것은 `acknowledged_warnings`에 줍니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#결과).
