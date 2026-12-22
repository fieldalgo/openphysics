# Fixed

## English

- Studio server: **an IGES file whose first line numbers its sequence with zeros (`S0000001`) is read as IGES.** The listing route accepted only blanks before the sequence number 1 in columns 74 to 80, so such a file, which many writers produce, went to the STEP reader and was refused. It now accepts blanks or zeros there, the same rule as the CAD worker and contract version 16 section 3.

## 한국어

- Studio 서버: **첫 줄의 순번을 0으로 채운 IGES 파일(`S0000001`)도 IGES로 읽습니다.** 목록 경로는 74–80열에서 순번 1 앞에 공백만 받아서, 많은 작성기가 쓰는 이런 파일이 STEP 읽기로 가서 거절되었습니다. 이제 그 자리에 공백이나 0을 받으며, CAD 작업기와 계약 버전 16 3절과 같은 규칙입니다.
