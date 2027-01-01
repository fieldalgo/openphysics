# Changed

## English

- `simcase` Studio CAD: the expected time and the advisory memory of a coupled thermoelastic run whose thermal expansion is a table
  now follow what such a run does: it factors the heat at every solve and keeps the structure's factorization
  ([version 16 section 21.2](docs/packages/simcase/cad_document_v16.md#212-the-count-before-meshing)). On fourteen runs the
  earlier time was 2 to 11 times the measured one, and seven runs of 218 to 706 s were warned of the 900 s limit; one of them still is.
  Nothing that was accepted is refused, and the results do not change.

## 한국어

- `simcase` Studio CAD: 열팽창 계수가 표인 결합 열탄성 실행의 예상 시간과 안내 메모리가 이제 실행이 하는 일을 따릅니다. 열은 풀 때마다 분해하고 구조의
  분해는 지닙니다([버전 16 21.2절](packages/simcase/cad_document_v16.md#212-메시-전의-셈)). 실행 14개에서 전의 예상 시간은 잰 시간의 2~11배였고,
  218~706초 걸린 일곱 실행에 900초 한도를 경고했습니다. 그 가운데 하나는 아직 경고합니다. 받아들이던 실행을 거절하지 않으며 결과는 바뀌지 않습니다.
