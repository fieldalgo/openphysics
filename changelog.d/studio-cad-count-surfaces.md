# Changed

## English

- `simcase` Studio: **the count before meshing no longer refuses flat plates that fit.** The expected tetrahedra now include those beside flat faces, and a flat sheet thinner than the mesh size counts as one prism thick. Four 200 × 200 × 1 mm plates at 2 mm were refused at a count of over 733,540; they count 383,347 now and mesh to 286,094. A plate about as thick as the size was counted up to 1.8 times too low, so that one could be refused only after meshing. Imported parts with many small curved faces are counted about as roughly as before, some up to 2.7 times too high. [CAD document version 16 section 21.3](docs/packages/simcase/cad_document_v16.md#213-how-the-tetrahedra-are-counted).

## 한국어

- `simcase` Studio: **메시 전의 셈이 들어갈 평평한 판을 더는 거부하지 않습니다.** 예상 사면체 수가 이제 평평한 면 곁의 사면체를 세고, 메시 크기보다 얇은 평평한 판을 각기둥 한 겹으로 셉니다. 200 × 200 × 1 mm 판 넷은 2 mm에서 733,540개가 넘는다며 거부됐는데, 이제 383,347개로 세고 메시는 286,094개입니다. 두께가 크기와 비슷한 판은 많게는 1.8배 적게 세어, 메시를 만든 뒤에야 거부될 수 있었습니다. 작은 곡면이 많은 가져온 부품은 전과 비슷하게 거칠게 세며, 많게는 2.7배로 셉니다. [CAD 문서 버전 16의 21.3절](packages/simcase/cad_document_v16.md#213-사면체를-세는-식).
