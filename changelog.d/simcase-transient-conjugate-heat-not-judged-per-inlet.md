# Fixed

## English

- `simcase`: **`I-INLET-UNSETTLED` is told per inlet.** In a transient conjugate heat run that ends before it settles, an inlet warning at one inlet dropped the info for every inlet, and the info named only the first inlet. Each inlet without an inlet warning of its own is now told at its own path; a document with one inlet is told as before. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **`I-INLET-UNSETTLED`를 입구마다 알립니다.** 자리 잡기 전에 끝나는 과도 공액 열전달 실행에서 한 입구의 입구 경고가 모든 입구의 정보를 지웠고, 정보는 첫 입구만 가리켰습니다. 이제 자기 입구 경고가 없는 입구마다 그 경로에 알리고, 입구가 하나인 문서에는 전과 같이 알립니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
