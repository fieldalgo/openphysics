# Fixed

## English

- Studio CAD worker: **a face in the meshing PLC is named after the original face whose exact surface holds it, when the kernel puts its interior point on two faces.** The kernel reads a distance below its tolerance as 0. Torus face 4480 of NIST CTC-05 (part X3, 3.71 mm²) had its interior point 0.6 µm from the surface of the neighbouring torus 4448, so it was named 4448. Its 49 facets were tagged 4448, so the PLC had no entry for 4480 and 4448's entry covered both faces. The replay was not refused, but a check per face would miss 4480. Across the 517 distinct PLC requests the CAD tests make, 512 replies are unchanged. The other five are X3 at h 8, 10, 12, 15 and 20: the PLC's vertices, facets and locked list are unchanged, and only those 49 tags and the curved list differ. Faces within the tolerance are now ranked by the distance to their exact plane or analytic surface; a free-form face keeps the kernel's distance. A test checks that every X3 face is a PLC tag at h 8, 10 and 20, and that every curved face has its own entry.

## 한국어

- Studio CAD 작업기: **커널이 면의 내부점을 두 면 위에 있다고 판정하면, 메시용 PLC의 그 면은 정확한 곡면이 그 점을 담는 원래 면의 이름을 받습니다.** 커널은 허용오차보다 작은 거리를 0으로 읽습니다. NIST CTC-05(부품 X3)의 원환면 4480(3.71 mm²)은 내부점이 이웃 원환면 4448의 곡면에서 0.6 µm 떨어져 있어 4448로 이름 붙었습니다. 그 facet 49개가 4448 태그를 받아, PLC에는 4480의 항목이 없었고 4448의 항목이 두 면을 함께 담았습니다. replay는 거부되지 않았지만, 면마다 하는 검사는 4480을 놓쳤을 것입니다. CAD 테스트가 보내는 서로 다른 PLC 요청 517개 중 512개의 응답은 그대로입니다. 나머지 5개는 h 8, 10, 12, 15, 20의 X3이며, PLC의 꼭짓점, facet, locked 목록은 그대로이고 그 태그 49개와 curved 목록만 달라집니다. 이제 허용오차 안의 면들을 정확한 평면 또는 해석 곡면까지의 거리로 순위를 매기며, 자유곡면은 커널의 거리를 그대로 씁니다. 테스트는 h 8, 10, 20에서 X3의 모든 면이 PLC 태그로 있고 모든 곡면이 자기 항목을 갖는지 확인합니다.
