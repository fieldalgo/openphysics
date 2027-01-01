# Changed

## English

- The CAD worker measures an assembly's bodies (volume, area, bounding box and
  void count) on all cores at once instead of one after another, and reads the
  answers in the bodies' order, so the reply is the same to the byte and a
  refusal names the same body. Eight bodies of NIST CTC-02 took 4.5 s instead
  of 15.6 s, and 64 instances of a revolved part 2.2 s instead of 4.0 s, with
  the same peak memory.

## 한국어

- CAD 작업기가 조립품의 바디를 하나씩 재지 않고(부피, 면적, 경계 상자, 빈 곳 수)
  모든 코어에서 한꺼번에 재며, 답은 바디의 차례대로 읽습니다. 그래서 응답은
  바이트까지 같고 거절도 같은 바디를 가리킵니다. NIST CTC-02의 바디 여덟 개가
  15.6초 대신 4.5초, 회전체 부품 64개 자리가 4.0초 대신 2.2초 걸렸고, 최대 메모리는
  같습니다.
