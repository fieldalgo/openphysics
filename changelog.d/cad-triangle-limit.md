# Fixed

## English

- A model whose surfaces need more than the CAD worker's 300,000 triangles (all bodies together) is refused with
  `CAD_MESH_UNSUPPORTED` `reason` `triangles`, the count when sampling stopped (`triangles`) and the limit (`limit`).
  Before, the refusal was `surface` and named the last face sampled, which samples well (six 250 × 250 × 0.8 mm plates
  at h 2.4 mm). The limit is unchanged.

## 한국어

- 표면에 CAD 작업기의 삼각형 한도 300,000개(모든 바디 합계)보다 많은 삼각형이 드는 모델은 `CAD_MESH_UNSUPPORTED`
  `reason` `triangles`로 거부되고, 샘플링이 멈춘 때의 개수(`triangles`)와 한도(`limit`)를 싣습니다. 전에는 `surface`로
  거부되어 마지막으로 샘플링한 면을 탓했지만, 그 면은 멀쩡히 샘플링됩니다(250 × 250 × 0.8 mm 판 6장, h 2.4 mm).
  한도는 그대로입니다.
