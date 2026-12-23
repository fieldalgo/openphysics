# Changed

## English

- CAD worker: an assembly whose part definitions each import solids of one STEP file reads that file once per request.
  The reader chose between reading one solid alone (parsing the whole text for it) and reading the whole text once by
  the number of solids each part definition imports, so with the import cache on, every part definition parsed the
  text again; it now counts the solids the whole request imports of the text.

## 한국어

- CAD 작업기: 부품 정의마다 한 STEP 파일의 솔리드를 가져오는 조립체는 그 파일을 요청마다 한 번만 읽습니다. 읽기는
  솔리드 하나만 읽을지(그것을 위해 텍스트 전체를 해석함) 텍스트 전체를 한 번 읽을지를 부품 정의마다 가져오는 솔리드
  수로 정했기 때문에, 가져오기 캐시가 켜져 있으면 부품 정의마다 텍스트를 다시 해석했습니다. 이제 요청 전체가 그
  텍스트에서 가져오는 솔리드 수로 정합니다.
