# Changed

## English

- `simcase`: **U11's factor of `thermal.transient_buoyant2d` is recorded, not asserted.** The run estimate's registered bound, within a factor of 3 of the measured time on a 32 × 32 cavity of 50 steps, is not met (ratios 3.15 and 3.05; 2.50 in a third run), and the slow test asserting it failed. The item stays in the [register of criteria not met](docs/validation/registered-not-met.md) and on the kind's page with the bound, the case and the ratios; the slow test on that cavity now asserts what is met: the estimate's form, stated before the solve, and the measured time recorded in the result and its summary. The refusals beyond 24 h and 8 GB before any solve are asserted as before. The estimate's model is unchanged. See [transient buoyant flow documents](docs/packages/simcase/transient_buoyant_flow.md#validation).

## 한국어

- `simcase`: **`thermal.transient_buoyant2d`의 U11 배율을 단언하지 않고 기록합니다.** 걸음 50번의 32 × 32 공동에서 실행 추정이 측정 시간의 3배 안이라는 등록한 한계는 충족하지 못하며(비 3.15와 3.05, 세 번째 실행에서 2.50) 이를 단언하는 느린 테스트는 실패했습니다. 이 항목은 한계, 사례, 비와 함께 [미충족 기준 등록부](validation/registered-not-met.md)와 종류의 문서에 남고, 그 공동의 느린 테스트는 이제 충족하는 것을 단언합니다: 풀기 전에 알리는 추정의 형태, 결과와 그 요약에 기록되는 측정 시간. 24 h와 8 GB를 넘는 실행을 풀기 전에 거부하는 것은 전과 같이 단언합니다. 추정의 모형은 바뀌지 않습니다. [과도 부력 유동 문서](packages/simcase/transient_buoyant_flow.md#검증) 참고.
