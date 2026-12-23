# Changed

## English

- simcase: **the CAD support page names the apex step of `repair`**. A closed solid that fails only the cone-apex tests (`SmSurface #5`, `SmSurfOfRevolution #10`) is handed to a following `repair`, which sets each cone row within `gap_mm` of its apex onto the apex (`method` `"apex"`). NIST STC-07 (AP242 edition 3) opens this way. The Korean page also says the per-path memory advice in the same terms as the English one.

## 한국어

- simcase: **CAD 지원 페이지가 `repair`의 꼭짓점 단계를 적습니다**. 원뿔 꼭짓점 시험(`SmSurface #5`, `SmSurfOfRevolution #10`)에만 실패하는 닫힌 솔리드는 뒤따르는 `repair`로 넘어가고, 그 수리는 꼭짓점에서 `gap_mm` 안에 있는 원뿔 줄을 꼭짓점에 맞춥니다(`method` `"apex"`). NIST STC-07(AP242 3판)이 이렇게 열립니다. 한국어 페이지는 경로별 메모리 조언도 영어 페이지와 같은 말로 적습니다.
