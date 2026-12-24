# Changed

## English

- `simcase`: the shared `W-CELSIUS-AS-KELVIN` now reads lists of temperatures, for every document kind: a tagged array, a short list of quantity strings and a `valid.temperature` range. Each element counts for "another temperature of at least 250 K". A list of prescribed temperatures warns when any element written in K or mK is below 150 K; a table's temperature axis (k(T), σ(T), Seebeck) and a `valid` range warn only when every point is, so a cryogenic table from 4 K that reaches room temperature stays silent beside a 300 K wall. One warning per list path, naming the elements below 150 K and suggesting the list in °C; it is acknowledged by an `accept` on the list's value object, not by the physics entry's. A phase-change document gets no second warning at a list path where its kind's own rule warned. A list all at or above 150 K, and an axis that reaches 150 K anywhere, stay silent. The repository's documents give no new warning. [Document format](docs/packages/simcase/document_format.md#celsius-written-as-kelvin-in-lists).

## 한국어

- `simcase`: 공용 `W-CELSIUS-AS-KELVIN`이 이제 모든 문서 종류에서 온도 목록을 읽습니다. 태그 배열, 양 문자열의 짧은 목록, `valid.temperature` 범위입니다. 원소 하나하나가 "250 K 이상인 다른 온도"로 셉니다. 고정 온도 목록은 K나 mK로 쓴 원소 하나라도 150 K 미만이면 경고하고, 표의 온도 축(k(T), σ(T), 제베크)과 `valid` 범위는 모든 점이 150 K 미만일 때만 경고하므로, 4 K에서 시작해 상온에 닿는 극저온 표는 300 K 벽 옆에서도 조용합니다. 목록 경로마다 경고는 하나이며, 150 K 미만인 원소를 밝히고 목록을 °C로 쓴 것을 제안합니다. 목록의 값 객체에 둔 `accept`로 인정하며, 물리 항목의 `accept`로는 인정하지 않습니다. 상변화 문서에서는 종류 자신의 규칙이 경고한 목록 경로에 경고를 더하지 않습니다. 모든 원소가 150 K 이상인 목록과 어디서든 150 K에 닿는 축은 조용합니다. 저장소의 문서에는 새 경고가 없습니다. [문서 형식](packages/simcase/document_format.md#목록에서-k로-쓴-섭씨-값).
