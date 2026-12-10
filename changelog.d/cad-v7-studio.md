# Added

## English

- Studio: **CAD version 7 refusals in English and Korean** (stage 5a, Studio side): a STEP file that cannot be added or imported (encoding, size, hash, read, empty, item, open, invalid), an edge whose faces share no edge or several chains, a fillet, chamfer or face edit the kernel refuses (with the largest radius that fits, in the document unit), a body the STEP writer cannot write, and a worker that does not answer in time. Each is worded from its code and parameters; the kernel's own text stays in the log and the details view. [Version 7 contract](docs/packages/simcase/cad_document_v7.md).
- Studio: **STEP file texts held once in a session file**. A 3D model whose document or runs hold STEP files is saved as a model3d session of version 3, with each text once in a table keyed by SHA-256; browser recovery and the Save size question count each text once. Sessions without STEP files are written as before. [Workspace](docs/packages/simcase/workspace.md#step-files-fillets-and-face-edits-version-7).
- Studio: **File › Import STEP… and File › Export › STEP file…**. Import reads the chosen file strictly, lists its solids with measures and the reader's warnings, and adds each picked closed solid as a body, the file and its imports in one Undo step (a new model named after the file when no CAD model is open); export writes the model's bodies to *model name*.step. [Workspace](docs/packages/simcase/workspace.md#step-files-fillets-and-face-edits-version-7).

## 한국어

- Studio: **CAD 버전 7 거부의 영어·한국어 문구**(5a단계의 Studio 부분): 더하거나 가져올 수 없는 STEP 파일(인코딩, 크기, 해시, 읽기, 빈 파일, 항목, 열린 솔리드, 유효하지 않음), 면이 모서리를 공유하지 않거나 여러 사슬에서 만나는 모서리, 커널이 거부한 필렛·모따기·면 편집(들어가는 가장 큰 반지름을 문서 단위로), STEP 작성기가 쓰지 못하는 바디, 제때 답하지 않은 작업기. 모두 코드와 매개변수로 문장을 만들고, 커널 자체의 문장은 로그와 자세히 보기에만 둡니다. [버전 7 계약](packages/simcase/cad_document_v7.md).
- Studio: **세션 파일에 STEP 파일 텍스트를 한 번만 저장**. 문서나 실행에 STEP 파일이 있는 3D 모델은 버전 3 model3d 세션으로 저장되며, 각 텍스트를 SHA-256을 키로 하는 표에 한 번만 담습니다. 브라우저 복구와 저장 크기 질문도 텍스트를 한 번씩만 셉니다. STEP 파일이 없는 세션은 이전처럼 씁니다. [작업 공간](packages/simcase/workspace.md#step-파일-필렛-면-편집버전-7).
- Studio: **파일 › STEP 가져오기…와 파일 › 내보내기 › STEP 파일…**. 가져오기는 고른 파일을 엄격하게 읽고, 솔리드를 측정값과 읽기 경고와 함께 보여 준 뒤, 고른 닫힌 솔리드마다 바디를 더합니다. 파일과 가져오기는 실행 취소 한 단계입니다(CAD 모델이 열려 있지 않으면 파일 이름의 새 모델). 내보내기는 모델의 바디를 *모델 이름*.step으로 씁니다. [작업 공간](packages/simcase/workspace.md#step-파일-필렛-면-편집버전-7).
