# Added

## English

- simcase: **Studio opens an assembly STEP file as an assembly** (CAD document version 16 section 4.2): one part definition per part of the file, read once at its own position, and one instance per placement, each fixed where the file places it, with the file kept once in the model. A mirrored or scaled placement, more than 64 instances or 32 part definitions, or a model over 128 KiB is refused with the reason, and importing chosen solids into a part stays the default beside it. Replacing the file keeps every instance that the new file still places, moves the ones the user did not move and names the others.

## 한국어

- simcase: **Studio가 조립체 STEP 파일을 조립체로 엽니다**(CAD 문서 버전 16 4.2절): 파일의 부품마다 자기 자리에서 한 번 읽는 부품 정의 하나, 배치마다 파일이 놓은 자리에 고정된 인스턴스 하나이며, 파일은 모델에 한 번 담깁니다. 대칭이나 배율 배치, 인스턴스 64개나 부품 정의 32개를 넘는 것, 128 KiB를 넘는 모델은 까닭과 함께 거부하며, 고른 솔리드를 부품으로 가져오는 것이 그 옆에서 기본값으로 남습니다. 파일을 바꾸면 새 파일이 여전히 놓는 인스턴스를 모두 지키고, 사용자가 옮기지 않은 것은 새 자리로 옮기며, 나머지는 알림에 적습니다.
