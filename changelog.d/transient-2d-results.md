# Changed

## English

- `galerkin`, `simcase`: **2D transient eddy currents need less memory and time for their results.** The element fields of all instants were formed in one piece and then copied. They are now formed for 16 instants at a time: a planar document with 2,000 steps takes 9.3 s instead of 14.4 s and at most 2.1 GiB instead of 5.8 GiB, an axisymmetric one 9.1 s instead of 14.4 s. Planar results keep every bit; the Joule power of an axisymmetric run can change in the last digit. [Transient eddy currents](docs/packages/galerkin/transient_eddy_current.md).

## 한국어

- `galerkin`, `simcase`: **2D 과도 와전류가 결과를 만드는 데 드는 메모리와 시간이 줄었습니다.** 모든 시각의 요소별 장을 한꺼번에 만들고 복사하던 것을 16개 시각씩 만듭니다. 2,000걸음인 평면 문서가 14.4초에서 9.3초로, 최고 메모리가 5.8 GiB에서 2.1 GiB로 줄었고, 축대칭 문서는 14.4초에서 9.1초로 줄었습니다. 평면 결과는 비트까지 같고, 축대칭의 줄 손실은 마지막 자리가 바뀔 수 있습니다. [과도 와전류](packages/galerkin/transient_eddy_current.md).
