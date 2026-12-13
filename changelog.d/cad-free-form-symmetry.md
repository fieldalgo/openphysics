# Fixed

## English

- Studio CAD: **a model symmetric about a plane with free-form faces meshes again at fine sizes.** Since the chart sampling of stage 5c, the part corpus's symmetric loft (MQ5b) was refused as a sliver at h = 0.5 mm: its faces' samples were mirror images, and two with their images are four points on one circle, which the mesher could fill with a flat tetrahedron. Each sample inside a free-form face now moves along the face by 1 % of its shortest side; the loft meshes with a smallest V/h³ of 1.38e-4, and every face stays within its curve tolerance. [CAD document version 9](docs/packages/simcase/cad_document_v9.md).

## 한국어

- Studio CAD: **평면에 대칭이고 자유 곡면이 있는 모델이 작은 크기에서 다시 메시가 됩니다.** 단계 5c의 차트 표본 이후 부품 코퍼스의 대칭 로프트(MQ5b)가 h = 0.5 mm에서 sliver로 거부되었습니다. 면들의 표본이 거울상이었고, 두 점과 그 거울상은 한 원 위의 네 점이라 메시 생성기가 납작한 사면체로 채울 수 있었습니다. 이제 자유 곡면 안쪽 표본마다 가장 짧은 변의 1 %만큼 면을 따라 옮깁니다. 로프트는 가장 작은 V/h³ 1.38e-4로 메시가 되고, 모든 면이 곡선 허용오차 안에 남습니다. [CAD 문서 버전 9](packages/simcase/cad_document_v9.md).
