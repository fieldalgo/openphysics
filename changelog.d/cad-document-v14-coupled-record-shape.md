# Changed

## English

- `simcase`: **CAD document version 14 fixes the shape of the coupled structural record.** In `cad-structural-v3`, `values` holds at most one `coupling`, after `heat`, for a coupled Joule heat study or coupled thermo-elasticity; a run whose only coupling is an elastic table has none. With coupled thermo-elasticity and maps kept, the temperature, displacement and stress fields are lists, one per saved time, followed by `saved_s`, and the surface stays at the load time. Summaries name the iteration count `coupling/iterations` after the heat part and add the thermal strain extremes after the structure part.

## 한국어

- `simcase`: **CAD 문서 버전 14가 연성 구조 기록의 모양을 정합니다.** `cad-structural-v3`에서 `values`는 연성 Joule 열 스터디나 열탄성 연성일 때 `heat` 뒤에 `coupling`을 하나만 가지며, 탄성 표만 있는 실행에는 없습니다. 열탄성 연성이고 장을 남기면 온도, 변위, 응력 장은 저장 시각마다 하나인 목록이고 그 뒤에 `saved_s`가 오며, 표면은 하중 시각에 머뭅니다. 요약은 반복 수를 열 부분 뒤에 `coupling/iterations`로 적고, 구조 부분 뒤에 열변형률 극값을 더합니다.
