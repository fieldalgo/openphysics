# Changed

## English

- `simcase` Studio: **the order 2 `CAD_MESH_LIMIT` `unknowns` refusal says how many tetrahedra the estimate expects and how many the target sizes alone would make** (CAD document version 16 section 15.6). `params` gain `tetrahedra`, the expected tetrahedra rounded up, and `volume_tetrahedra`, the estimate's volume term 6.3 Σ V_b / s_b³ rounded up. When the first is much larger than the second, thin walls, graded surfaces or local sizes set the mesh, and a larger mesh size barely lowers the unknowns. `simcase.studio.cad_mesh.volume_tetrahedra` computes the term; `estimate_tetrahedra` uses it, so the estimate is unchanged. Order 1 refusals and estimate answers do not change.

## 한국어

- `simcase` Studio: **order 2 `CAD_MESH_LIMIT` `unknowns` 거부가 추정이 예상하는 사면체 수와 목표 크기만으로 생길 사면체 수를 알려 줍니다**(CAD 문서 버전 16 15.6절). `params`에 올림한 예상 사면체 수 `tetrahedra`와, 추정의 부피 항 6.3 Σ V_b / s_b³를 올림한 `volume_tetrahedra`가 더해집니다. 앞의 수가 뒤의 수보다 훨씬 크면 얇은 벽, 표면 등급 또는 국소 크기가 메시를 정하므로 메시 크기를 키워도 미지수가 거의 줄지 않습니다. 이 항은 `simcase.studio.cad_mesh.volume_tetrahedra`가 계산하고 `estimate_tetrahedra`도 이를 쓰므로 추정값은 그대로입니다. order 1 거부와 추정 답은 바뀌지 않습니다.
