# Changed

## English

- `simcase`: **an assembly replaces a part definition's STEP file through the part edit, and Studio asks before saving while contact pairs are unconfirmed.** `replaceCadFile` takes a part document; in an assembly Studio calls it through `editCadPart`, with the file's ID within its part definition. When a replacement drops a `separated` entry because a body ID no longer exists, its row says the state is lost and it stays warned before every run of the session. Saving with unconfirmed pairs asks first, naming them, since a reopen cannot flag a `changed` row or a dropped entry again. Results says which unconfirmed pairs a run used, and the steady heat run sends them and shows the warning too. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **조립체는 부품 정의의 STEP 파일을 부품 편집으로 바꾸고, 확인하지 않은 접촉 쌍이 있으면 Studio가 저장 전에 묻습니다.** `replaceCadFile`은 부품 문서를 받습니다. 조립체에서 Studio는 부품 정의 안의 파일 ID로 `editCadPart`를 거쳐 부릅니다. 몸체 ID가 사라져 교체가 `separated` 항목을 삭제하면, 그 행은 상태가 사라졌다고 알리고 세션 동안 실행할 때마다 경고합니다. 확인하지 않은 쌍이 있을 때 저장하면 그 쌍을 적어 먼저 묻습니다. 다시 열면 `changed` 행과 삭제된 항목을 다시 표시할 수 없기 때문입니다. 결과는 실행이 쓴 미확인 쌍을 알려 주고, 정상 열해석 실행도 그 쌍을 보내고 경고를 보입니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
