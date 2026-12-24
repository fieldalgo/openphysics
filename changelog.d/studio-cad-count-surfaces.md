# Changed

## English

- `simcase` Studio: **the count before meshing no longer refuses flat plates that fit.** The expected tetrahedra now include those beside flat faces, and a flat sheet thinner than the mesh size counts as one prism thick. Four 200 × 200 × 1 mm plates at 2 mm were refused at a count of over 733,540; they count 383,347 now and mesh to 286,094. A plate about as thick as the size was counted up to 1.8 times too low, so that one could be refused only after meshing. Imported parts with many small curved faces are counted about as roughly as before, some up to 2.7 times too high. [CAD document version 16 section 21.3](docs/packages/simcase/cad_document_v16.md#213-how-the-tetrahedra-are-counted).
- `simcase` Studio: **the estimated memory and time of a second-order structure follow the present solver.** Where PyAMG loads, the time is 3.801 s per 1,000 tetrahedra (4.925 s without it), and the memory line is 23.969 MB per 1,000 (20.522 before). A mesh that fits the limit of 820,000 unknowns is not refused before meshing for memory at the default limit. Under a lowered memory limit some second-order meshes are now refused before meshing that were tried before: at 4,096 MB, counts of about 87,750 to 102,250 tetrahedra. [Section 15.6](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio: **메시 전의 셈이 들어갈 평평한 판을 더는 거부하지 않습니다.** 예상 사면체 수가 이제 평평한 면 곁의 사면체를 세고, 메시 크기보다 얇은 평평한 판을 각기둥 한 겹으로 셉니다. 200 × 200 × 1 mm 판 넷은 2 mm에서 733,540개가 넘는다며 거부됐는데, 이제 383,347개로 세고 메시는 286,094개입니다. 두께가 크기와 비슷한 판은 많게는 1.8배 적게 세어, 메시를 만든 뒤에야 거부될 수 있었습니다. 작은 곡면이 많은 가져온 부품은 전과 비슷하게 거칠게 세며, 많게는 2.7배로 셉니다. [CAD 문서 버전 16의 21.3절](packages/simcase/cad_document_v16.md#213-사면체를-세는-식).
- `simcase` Studio: **2차 구조의 예상 메모리와 시간이 지금의 풀이기를 따릅니다.** PyAMG를 불러올 수 있으면 시간은 사면체 1,000개당 3.801초(없으면 4.925초), 메모리 선은 1,000개당 23.969 MB입니다(전에는 20.522). 기본 메모리 한도에서는 미지수 820,000개 한도에 드는 메시를 메시 전에 메모리 때문에 거부하지 않습니다. 메모리 한도를 낮춘 경우에는 전에 시도하던 2차 메시 일부를 이제 메시 전에 거부합니다. 4,096 MB에서는 사면체 약 87,750~102,250개로 센 메시입니다. [15.6절](packages/simcase/cad_document_v16.md).
