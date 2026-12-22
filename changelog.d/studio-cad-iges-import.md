# Added

## English

- Studio: **File › Import STEP… also imports IGES files** (.igs, .iges), with a worker that reads them.
  - The solid list is then titled *Import IGES* and shows the length unit the file states; lengths are shown in mm.
  - A body sewn from trimmed surfaces says that its faces carry the kernel translation's numbers, so a changed file may number them differently.
  - The refusals are in words: a Compressed ASCII or Binary IGES file (save it as Fixed ASCII IGES or as STEP), a model space scale other than 1 (export it again with a scale of 1), a transformation that mirrors or scales a solid (bodies are placed by rotations and translations only), and a file that is neither STEP nor IGES (its first line is quoted).

## 한국어

- Studio: **파일 › STEP 가져오기…로 IGES 파일(.igs, .iges)도 가져옵니다.** IGES를 읽는 작업기가 있어야 합니다.
  - 이때 솔리드 목록 제목은 *IGES 가져오기*이고, 파일이 밝힌 길이 단위를 보입니다. 길이는 mm로 보입니다.
  - 다듬은 곡면을 꿰매 만든 바디는 면 번호가 커널 번역의 번호라서 파일이 바뀌면 번호가 달라질 수 있다고 알립니다.
  - 거절은 문장으로 알립니다:
    - 압축 ASCII·바이너리 IGES: 고정 ASCII IGES나 STEP으로 저장하세요.
    - 1이 아닌 모델 공간 축척: 축척 1로 다시 내보내세요.
    - 솔리드를 대칭하거나 축척하는 변환: 바디는 회전과 이동으로만 배치합니다.
    - STEP도 IGES도 아닌 파일: 첫 줄을 인용합니다.
