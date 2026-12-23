# Fixed

## English

- Studio CAD: **the mesh of an imported part names each face's triangles after that face.** Where a face's boundary in the file does not quite close, the worker picks a point on the face's edge, and could take the face for its tangent neighbour: the neighbour then had both faces' triangles and the face none, so a condition on it found nothing and one on the neighbour acted on both. Seen on NIST FTC-07 (AP242 edition 2, 23 faces) and FTC-11 (AP242 edition 2, one face).
- Studio CAD: **a part and the air box around it share every face.** The same mistake left faces out of the contact: one on NIST CTC-05, whose heat run was then refused with a message about the mesh, and 27 on FTC-07 (AP242 edition 2).
- Studio CAD: **a face the mesh would name otherwise than the contacts is refused by name.** The worker now checks that every face has its own part of the surface mesh and that the faces it shares are those the model's contacts list (`CAD_MESH_UNSUPPORTED`, `surface` or `contact`, with the face).

## 한국어

- Studio CAD: **가져온 부품의 메시에서 면마다 삼각형이 제 면의 이름을 가집니다.** 파일에서 면의 테두리가 꼭 닫히지 않으면 작업기가 면의 모서리에서 점을 고르고, 그 면을 접하는 이웃 면으로 볼 수 있었습니다. 그러면 이웃 면이 두 면의 삼각형을 모두 갖고 그 면에는 하나도 없어서, 그 면에 준 조건은 대상을 찾지 못하고 이웃 면에 준 조건은 둘 다에 걸렸습니다. NIST FTC-07(AP242 2판, 면 23개)과 FTC-11(AP242 2판, 면 하나)에서 보였습니다.
- Studio CAD: **부품과 그것을 감싸는 공기 상자가 모든 면을 공유합니다.** 같은 잘못으로 접촉에서 빠지는 면이 있었습니다. NIST CTC-05에서는 하나가 빠져 열 해석이 메시에 관한 말로 거부되었고, FTC-07(AP242 2판)에서는 27개가 빠졌습니다.
- Studio CAD: **메시가 접촉과 다르게 이름 붙일 면은 이름을 들어 거부합니다.** 이제 작업기가 면마다 표면 메시에 제 몫이 있는지, 공유하는 면이 모델의 접촉이 나열한 면과 같은지 확인합니다(`CAD_MESH_UNSUPPORTED`, `surface` 또는 `contact`, 그 면과 함께).
