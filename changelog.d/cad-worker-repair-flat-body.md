# Changed

## English

- CAD worker: **a repair with `patch_holes` of a body whose faces all lie in one plane is refused `CAD_REPAIR` `invalid` with checks `["volume"]`** (contract version 16 section 5.1), `volume_mm3` null, before any sewing; it was refused `kernel`. All faces must be planes and every vertex within 1e-9 of the bounding-box diagonal of one plane, so a part far from the origin is judged the same. A single rectangle declared a solid gives it.

## 한국어

- CAD 작업기: **모든 면이 한 평면에 있는 바디를 `patch_holes`로 고치려 하면 꿰매기 전에 `CAD_REPAIR` `invalid`, checks `["volume"]`로 거부합니다**(계약 버전 16 5.1절). `volume_mm3`은 null입니다. 전에는 `kernel`로 거부했습니다. 모든 면이 평면이고 모든 꼭짓점이 한 평면에서 경계 상자 대각선의 1e-9 안에 있어야 하므로, 원점에서 먼 부품도 같게 판정합니다. 솔리드로 선언된 사각형 하나가 그렇습니다.
