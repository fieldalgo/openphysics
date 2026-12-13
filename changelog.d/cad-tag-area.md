# Fixed

## English

- Studio CAD: **a PLC tag that covers several faces has their summed exact area.** A sweep's side along lines and arcs is one face per segment with one reference, and the mesh's volume bound and the boundaries' `cad_area_mm2` took only the first such face: on `c9_sweep_bend` the side's 197.39 mm² bend instead of its 448.72 mm², a volume bound 2.3 times too small. The bound is now that of the whole part the tag covers, as documented.

## 한국어

- Studio CAD: **여러 면을 덮는 PLC 태그의 정확한 넓이는 그 면들의 합입니다.** 선과 호를 따라 훑은 옆면은 구간마다 한 면이고 참조는 하나인데, 메시 부피 상한과 boundaries의 `cad_area_mm2`는 그런 면 가운데 첫 면만 썼습니다. `c9_sweep_bend`에서는 옆면 448.72 mm² 대신 굽은 부분 197.39 mm²였고, 부피 상한이 2.3배 작았습니다. 이제 상한은 문서대로 태그가 덮는 부분 전체의 것입니다.
