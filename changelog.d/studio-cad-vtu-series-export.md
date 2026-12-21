# Fixed

## English

- Studio: **"Results (VTU per saved time, ZIP)" downloads the ZIP of every saved time.** For a transient heat run, or a Joule run with saved times, the export asked the server for time index -1. The server refuses that for a record with saved times, and the saved file held the refusal instead of results. The request now leaves the time index out, and the ZIP holds one `fields_<k>.vtu` per saved time and `fields.pvd`. A thermo-structural run keeps one map, so it now offers "Results (VTU)" and downloads one VTU; it used to be labelled as a ZIP of every saved time.

## 한국어

- Studio: **"결과 (저장 시각마다 VTU, ZIP)"가 모든 저장 시각의 ZIP을 받습니다.** 과도 열 실행이나 저장 시각이 있는 줄 가열 실행에서 내보내기가 서버에 시각 색인 -1을 요청했습니다. 서버는 저장 시각이 있는 기록에 대해 이 요청을 거절하므로, 저장된 파일에는 결과 대신 거절 응답이 들어 있었습니다. 이제 요청에서 시각 색인을 빼며, ZIP에는 저장 시각마다 `fields_<k>.vtu` 하나와 `fields.pvd`가 들어 있습니다. 열-구조 실행은 지도를 하나만 담으므로 이제 "결과 (VTU)"로 나오고 VTU 하나를 받습니다. 예전에는 모든 저장 시각의 ZIP이라고 표시되었습니다.
