# Fixed

## English

- `simcase`: **replacing a STEP file no longer gives an import another solid.** STEP numbers its entities anew when a file is written again, so an import's solid number could name no solid, or another solid, in the new text; the second case replaced the body silently. Before *Replace…* changes a file, Studio now lists both texts and checks every import that reads it: when the new file has no solid at the import's number, or another one (other product names or face count, or measures that miss the old solid's while a same-named solid meets them within the tolerances for files from other CAD systems), the replacement is refused with `CAD_IMPORT` `item` or `renumbered`, naming the new file's solids of the same name, and nothing changes. The same solid at a changed size is accepted and its contacts are matched. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- `simcase`: **STEP 파일을 교체해도 가져오기가 다른 솔리드를 받지 않습니다.** STEP은 파일을 다시 쓸 때 엔티티 번호를 새로 매기므로, 가져오기의 솔리드 번호가 새 텍스트에서 아무 솔리드도 가리키지 않거나 다른 솔리드를 가리킬 수 있었고, 뒤의 경우에는 바디가 말없이 바뀌었습니다. 이제 *교체…*가 파일을 바꾸기 전에 Studio는 두 텍스트를 나열하고 그 파일을 읽는 가져오기를 모두 확인합니다. 새 파일의 그 번호에 솔리드가 없거나 다른 솔리드가 있으면(제품 이름이나 면 개수가 다르거나, 다른 CAD 시스템 파일의 허용치 안에서 이름이 같은 다른 솔리드가 이전 측정값과 맞는데 그 번호의 솔리드는 맞지 않으면) `CAD_IMPORT` `item` 또는 `renumbered`로 거부하고 새 파일에서 이름이 같은 솔리드를 적으며, 아무것도 바꾸지 않습니다. 크기만 바뀐 같은 솔리드는 받아들이고 그 접촉을 맞춥니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
