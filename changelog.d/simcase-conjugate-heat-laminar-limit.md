# Fixed

## English

- `simcase`: **a steady conjugate heat document (`thermal.conjugate2d`) now says when its channel flow is past the
  laminar range**, as the transient kind already did. When the fluid is one straight channel, the summary gives
  `duct_flow` (hydraulic diameter, solved mean speed, Reynolds number, laminar limit), and above 2300 the run warns
  `W-LAMINAR-LIMIT` at `physics.<name>`, once, in the log and the summary. The two kinds share one check. A water
  channel 30 × 9 mm at Re 2350 and 9 mm of water over a copper plate at Re 5400 were silent before and warn now; at Re 2250 the
  channel stays silent, and no array or other summary value of any run changes. A fluid that is not one whole
  rectangle (a chip in the channel, two channels, a bend) still gets no Reynolds number in either kind: see the limits.
  [Conjugate heat documents](docs/packages/simcase/conjugate_heat.md#limitations).

## 한국어

- `simcase`: **정상 켤레 열전달 문서(`thermal.conjugate2d`)도 이제 채널 유동이 층류 범위를 넘으면 알립니다**. 과도 종류는
  이미 그랬습니다. 유체가 곧은 채널 하나이면 요약이 `duct_flow`(수력 직경, 풀린 평균 속도, 레이놀즈 수, 층류 한계)를
  주고, 2300을 넘으면 실행이 `physics.<name>`에서 `W-LAMINAR-LIMIT`를 로그와 요약에 한 번 냅니다. 두 종류가 한 검사를
  함께 씁니다. Re 2350의 30 × 9 mm 물 채널과 Re 5400의 구리판 위 9 mm 물 채널은 전에는 조용했고 이제 경고합니다. Re 2250에서는
  여전히 조용하며, 어느 실행의 배열이나 다른 요약 값도 바뀌지 않습니다. 직사각형 하나가 아닌 유체(채널 안의 칩, 채널 둘,
  꺾인 채널)는 두 종류 모두에서 여전히 레이놀즈 수가 없습니다. 한계를 보십시오.
  [켤레 열전달 문서](packages/simcase/conjugate_heat.md#한계).
