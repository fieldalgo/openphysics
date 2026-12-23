# Changed

## English

- CAD meshing: **a sampling again is begun while 1.1 times the longest sampling so far is left of the request's time, not twice.** Which samplings are made follows from their answers alone, so this changes no boundary: it only tries the next sampling where it may still fit, instead of refusing the request for time with much of the time left (the public NIST FTC-07 rd was refused at 36 s of 60 on a busy machine).

## 한국어

- CAD 메시: **요청 시간에 지금까지 가장 긴 표본의 두 배가 아니라 1.1배가 남아 있으면 다시 표본합니다.** 어떤 표본을 할지는 표본의 답만으로 정하므로 경계는 바뀌지 않습니다: 시간이 많이 남았는데도 요청을 시간으로 거부하는 대신, 다음 표본이 아직 들어갈 수 있으면 시도합니다(공개 NIST FTC-07 rd는 바쁜 기계에서 60 s 중 36 s에 거부되었음).
