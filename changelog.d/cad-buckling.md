# Added

## English

- simcase: **Studio CAD documents can run a linear buckling study.** A `buckling` study (version 17 section 17) finds the lowest positive load factors of the solved bodies at element order 2: the factor by which every load, pressure, force and weight, may be multiplied before the part buckles. Its record `cad-buckling-v1` holds each factor with its residual and the stress at it, each body's largest stress and its material's yield strength, the prestress as the structural study of the same part records it, the buckling shapes and the warnings `W-BUCKLING-BELOW-LOAD` (the part buckles below the loads) and `W-BUCKLING-ABOVE-YIELD` (it yields first; the largest stress may sit at a sharp corner or a clamped edge, and the place is named). Order 1, a solved contact pair, a displacement held at a value other than 0, no load, and a part that the loads only pull are refused with their own reasons. The sweep summary, the exports and the estimate take the kind, with its own memory and time figures. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md#17-linear-buckling).

## 한국어

- simcase: **Studio CAD 문서에서 선형 좌굴 스터디를 돌릴 수 있습니다.** `buckling` 스터디(버전 17 17절)는 푸는 바디들의 가장 낮은 양의 하중계수를 2차 요소로 구합니다. 부품이 좌굴하기 전까지 압력, 힘, 무게 등 모든 하중에 곱할 수 있는 배수입니다. 기록 `cad-buckling-v1`에는 계수마다 잔차와 그때의 응력, 바디마다 가장 큰 응력과 재료의 항복 강도, 같은 부품의 구조 스터디가 기록하는 그대로의 예응력, 좌굴 모양, 경고 `W-BUCKLING-BELOW-LOAD`(주어진 하중보다 낮은 하중에서 좌굴)와 `W-BUCKLING-ABOVE-YIELD`(먼저 항복하며, 가장 큰 응력은 날카로운 모서리나 잡힌 가장자리에 있을 수 있어 그 자리를 적음)가 들어갑니다. 1차 요소, 푸는 접촉 짝, 0이 아닌 값으로 잡은 변위, 하중이 없는 경우, 하중이 당기기만 하는 부품은 저마다의 사유로 거절합니다. 훑기 요약, 내보내기, 추정도 이 종류를 받으며 메모리와 시간은 좌굴 자신의 수치를 씁니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md#17-선형-좌굴)을 보십시오.
