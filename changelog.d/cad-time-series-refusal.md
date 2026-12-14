# Changed

## English

- Studio CAD: `cad_sweep.time_series_csv` refuses a record without a transient heat part with `CAD_EXPORT` reason `maps` and the message "This run has no time series.", as the Studio's `cadTimeSeriesCsv` does, instead of a plain `ValueError`.

## 한국어

- Studio CAD: `cad_sweep.time_series_csv`는 과도 열 부분이 없는 기록을 일반 `ValueError` 대신 Studio의 `cadTimeSeriesCsv`와 같이 `CAD_EXPORT` 사유 `maps`, 메시지 "This run has no time series."로 거부합니다.
