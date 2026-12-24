# Added

## English

- Studio CAD: **a mesh size given to a face now divides the face itself when it is curved.** Before, only the volume beside it was refined, and a fillet or a hole stayed as coarse as the mesh size of the run and the curve tolerance made it. The triangles of the faces beside it grow gradually from the shared edge, and two bodies in contact share the smaller size. In a pulled strip with a hole, the largest stress goes from 2.63 to 3.06 times the applied stress with the hole's size alone (0.25 mm, the run at 8 mm); the reference is about 3.14. [Docs](docs/packages/simcase/cad_document_v16.md#23-a-mesh-size-on-a-curved-face).

## 한국어

- Studio CAD: **면에 준 메시 크기가 이제 굽은 면 자체도 나눕니다.** 전에는 면 옆의 부피만 잘게 나누어, 필릿이나 구멍은 실행의 메시 크기와 곡선 허용 오차가 정한 만큼 거친 채였습니다. 옆 면의 삼각형은 함께 쓰는 모서리에서부터 서서히 커지고, 맞닿은 두 바디는 작은 쪽 크기를 함께 씁니다. 구멍 뚫린 띠를 당길 때, 구멍의 크기만 바꾸어도(0.25 mm, 실행은 8 mm) 최대 응력이 가한 응력의 2.63배에서 3.06배가 됩니다. 기준값은 약 3.14입니다. [문서](packages/simcase/cad_document_v16.md#23-굽은-면에-준-메시-크기).
