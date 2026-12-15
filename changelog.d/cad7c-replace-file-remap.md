# Changed

## English

- `simcase`: **replacing a STEP file remaps an import whose solid the new file numbers differently.** When the same parts are written again, their STEP numbers change. Studio now finds each import's solid in the new file: the one with the same product names and placement, or, among several, the one whose volume and centroid match the old solid's within the tolerances for files from other CAD systems. It rewrites the import's number in the same history entry, so one Undo restores both, and says which number each import now reads. The remapped import's faces are numbered anew, so its conditions list them to pick again (in an assembly, on every instance of the part), and a fillet or chamfer on its edges refuses the replacement. A file whose solids cannot be told apart that way is still refused in words, naming the candidates. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- `simcase`: **STEP 파일을 교체할 때 새 파일이 번호를 다르게 매긴 솔리드로 가져오기를 다시 연결합니다.** 같은 부품을 다시 쓰면 STEP 번호가 바뀝니다. 이제 Studio는 새 파일에서 가져오기마다 솔리드를 찾습니다. 제품 이름과 배치가 같은 솔리드, 여럿이면 다른 CAD 시스템 파일의 허용치 안에서 부피와 중심이 이전 솔리드와 맞는 솔리드입니다. 가져오기의 번호를 같은 이력 항목에서 고쳐 쓰므로 실행 취소 한 번으로 둘 다 되돌리며, 가져오기마다 이제 읽는 번호를 알려 줍니다. 다시 연결된 가져오기는 면 번호가 새로 매겨지므로 그 조건은 면을 다시 고르도록 적고(조립체에서는 그 부품의 모든 인스턴스에서), 그 모서리의 필렛이나 모따기는 교체를 거부합니다. 이렇게 가려낼 수 없는 파일은 여전히 후보를 적은 말로 거부합니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
