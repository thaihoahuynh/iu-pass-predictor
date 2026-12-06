# PH035IU – Project 1: Pass Prediction, Ground Tracks & Doppler cho trạm mặt đất IU
## Kế hoạch học thuật + hướng dẫn thực hiện trong 7 ngày (xử lý dữ liệu D1–D3, viết báo cáo D4–D7)

> File này dành cho cả nhóm **và** để giao việc cho Claude Code. Phần code để Claude Code viết; file này chỉ nói **làm gì, vì sao, kết quả nên ra sao, và kiểm chứng thế nào**.
> Quy ước: tính toán nội bộ dùng **UTC**, khi trình bày thì ghi thêm giờ Việt Nam (UTC+7).

---

## 0. Tóm tắt (đọc phần này trước)

**Câu hỏi nghiên cứu** (theo đề: "trả lời một câu hỏi" ăn điểm hơn "demo một công cụ"):

> *"Một trạm mặt đất chi phí thấp đặt tại IU có thể dùng TLE công khai để bám vệ tinh ở băng UHF, S và X hay không? Và một bộ TLE còn dùng được bao lâu trước khi sai số trỏ anten vượt quá độ rộng búp sóng?"*

Có câu hỏi này thì cả 5 work package (WP) nối với nhau thành một mạch, thay vì là 5 bài tập rời:

| WP | Vai trò trong câu chuyện |
|---|---|
| WP1 – Lấy TLE ≥20 vệ tinh (VLEO/LEO/MEO/GEO) | Đầu vào thật, có ghi nguồn gốc dữ liệu |
| WP2 – SGP4 + chuỗi hệ tọa độ + Kepler 2 vật | Mô hình vật lý; chỉ ra Kepler hỏng ở đâu và **vì sao** (J2, lực cản) |
| WP3 – Lịch pass 7 ngày + Doppler UHF/S/X | Sản phẩm vận hành của trạm |
| WP4 – Độ suy giảm theo tuổi TLE (1/3/7 ngày) | **Trả lời câu hỏi chính**: tuổi TLE ↔ sai số trỏ ↔ độ rộng búp sóng |
| WP5 – Đối chiếu với quan trắc SatNOGS | Kiểm chứng với dữ liệu thực tế |

**Nguyên tắc cho tuần này:** làm **đủ cả 5 WP** (đề bắt buộc, và Data + Validation chiếm 30/100 điểm), nhưng mỗi WP chỉ làm **ở mức đủ sâu**. Thứ bị cắt là phần mở rộng và trang trí, không phải work package.

---

## 1. Đề bài → điểm số → ưu tiên

Thang điểm (100): Kỹ thuật 30 · Dữ liệu 15 · Kiểm chứng 15 · Báo cáo 15 · Code & khả năng tái lập 10 · Thuyết trình 10 · Làm việc nhóm 5.

4 điều kiện bắt buộc (thiếu là tối đa chỉ được điểm qua môn): **liên hệ bài giảng · code Python tự viết, giải thích được · dữ liệu thật tự lấy · kiểm chứng**.

### Giữ / Cắt

| GIỮ (không được thiếu) | CẮT hoặc làm tối thiểu |
|---|---|
| Tự viết chuỗi TEME→ECEF→ENU→Az/El/Range, rồi **so với skyfield** | Tự thu tín hiệu bằng RTL-SDR |
| Propagator Kepler 2 vật tự viết + biểu đồ sai số so với SGP4 | Propagator J2 giải tích đầy đủ (chỉ dùng công thức J2 để *giải thích*) |
| Thuật toán tìm pass tự viết (root-finding) + so với `skyfield.find_events` | GUI, web app |
| Bảng pass 7 ngày cho **cả 20+ vệ tinh** (CSV) + hình cho 3–4 vệ tinh tiêu biểu | Phân tích chi tiết từng vệ tinh |
| Nghiên cứu tuổi TLE trên ≥4 vệ tinh (mỗi quỹ đạo 1 cái) | Dùng ephemeris chính xác IGS SP3 làm "chuẩn" (để vào Future work) |
| SatNOGS: 5–15 quan trắc "good" tại 1 trạm gần + 1–2 pass phân tích Doppler từ waterfall | Fit Doppler tự động cho hàng trăm quan trắc |
| `python run_all.py` tạo lại **mọi** hình trong báo cáo | Test coverage đầy đủ (chỉ vài unit test then chốt) |
| Manifest ghi nguồn gốc dữ liệu (URL + thời điểm tải + epoch TLE) | — |
| Ghi rõ việc dùng AI + mọi thành viên giải thích được code | — |

---

## 2. Thông số chung (chốt ngay ngày 1)

### 2.1 Trạm mặt đất IU
- International University – VNU-HCM, Linh Trung, Thủ Đức.
- **Tọa độ (nhóm xác nhận trên Google Maps): φ = 10.877734° N, λ = 106.801854° E**, h = 36 m (Open-Meteo elevation API, độ cao so với mực nước biển; chênh lệch với độ cao ellipsoid WGS-84 không ảnh hưởng đáng kể tới Az/El, nêu trong phần Limitations). Ellipsoid WGS-84.
- Góc ngẩng tối thiểu (mask): **10°**.
- Ăng-ten giả định (để có độ rộng búp sóng cho WP4):

| Băng | f₀ (dùng xuyên suốt) | Ăng-ten giả định | HPBW ≈ 70λ/D |
|---|---|---|---|
| UHF | 437 MHz (băng nghiệp dư cubesat) | Cross-Yagi | ~30–40° (theo datasheet Yagi) |
| S | 2.2 GHz | Chảo 2.4 m | ≈ 4.0° |
| X | 8.2 GHz | Chảo 2.4 m | ≈ 1.07° |

> Điều kiện "trỏ được": sai số trỏ < **HPBW/2** (mất ~3 dB tại mép). Đây là ngưỡng để trả lời câu hỏi nghiên cứu.

### 2.2 Danh sách vệ tinh (≥20, phủ 4 loại quỹ đạo)
Gợi ý (để Claude Code lấy NORAD ID thật từ CelesTrak và **bỏ vệ tinh nào không còn TLE mới**):

| Loại | Định nghĩa dùng trong báo cáo | Gợi ý (5–6 vệ tinh mỗi nhóm) |
|---|---|---|
| VLEO | perigee < ~450 km | ISS (ZARYA), Tiangong (CSS/TIANHE), 2–3 cubesat đang tụt quỹ đạo (lấy từ nhóm CelesTrak `cubesat` hoặc `stations`, lọc theo độ cao) |
| LEO | 450–2000 km | **VNREDSat-1** (gắn với Việt Nam), Meteor-M N2-3 / N2-4, 2–3 cubesat UHF nghiệp dư có nhiều quan trắc SatNOGS, Hubble |
| MEO | 2000–35 000 km | 2 GPS (khối IIF/III), 1 Galileo, 1 GLONASS, 1 BeiDou-MEO, (tùy chọn) O3b mPOWER |
| GEO | ~35 786 km | **VINASAT-1 (132°E)**, **VINASAT-2**, Himawari-9, 1–2 vệ tinh GEO khác nhìn thấy từ TP.HCM |

Mẹo:
- Ưu tiên vệ tinh có NORAD ID < 100000 để định dạng TLE 2 dòng cổ điển còn dùng được. Nếu không thì tải dạng OMM (`FORMAT=json`), thư viện `sgp4` hỗ trợ dạng này.
- Vệ tinh dùng cho WP5 (SatNOGS) nên chọn **sau khi** truy vấn API xem vệ tinh nào có nhiều quan trắc "good" tại trạm gần Việt Nam (xem mục 4.5).

### 2.3 Cửa sổ thời gian
- Snapshot TLE: tải **một lần** vào ngày 1, lưu vào `data/raw/` và **commit vào repo**. Kết quả phải tái lập được dù CelesTrak cập nhật sau đó.
- Lịch pass: 7 ngày tính từ epoch snapshot (ví dụ 2026-12-07 00:00 UTC → 2026-12-14 00:00 UTC).

---

## 3. Lý thuyết cần đưa vào báo cáo (Chương 2, ~6–7 trang)

Chỉ viết những gì code thực sự dùng, và mỗi mục gắn với bài giảng (Lecture 1–3):

1. **Quỹ đạo Kepler**: 6 phần tử quỹ đạo, phương trình Kepler `M = E − e·sinE` (giải bằng Newton), từ phần tử → vector r, v trong hệ quán tính. Chu kỳ `T = 2π√(a³/μ)`.
2. **Nhiễu loạn & SGP4**:
   - Thế hấp dẫn J2 gây dịch nút lên: `dΩ/dt = −(3/2)·n·J2·(R_E/p)²·cos i` (ISS ≈ −5°/ngày) và quay cận điểm `dω/dt = (3/4)·n·J2·(R_E/p)²·(5cos²i − 1)`.
   - Lực cản khí quyển (hạng B* trong TLE), quan trọng nhất với VLEO.
   - **Phần tử TLE là phần tử "trung bình" (mean, theo lý thuyết SGP4), không phải phần tử tức thời (osculating)** → *không được* đưa thẳng phần tử TLE vào propagator Kepler (xem 4.2). Đây là ý học thuật quan trọng, nên nói rõ.
3. **Hệ tọa độ**: TEME (đầu ra SGP4) → ECEF/ITRF (quay theo GMST, tùy chọn thêm chuyển động cực) → ENU tại trạm → Az/El/Range. Công thức geodetic → ECEF trên WGS-84.
4. **Hình học tầm nhìn**: góc ở tâm Trái Đất ứng với mask ε: `λ = arccos(R_E·cos ε / (R_E + h)) − ε` → bán kính vùng phủ trên mặt đất; dùng để vẽ vòng tầm nhìn trên bản đồ.
5. **Doppler**: `ρ̇ = (ρ⃗ · v⃗_rel) / |ρ⃗|`, với `f_D = −f₀ · ρ̇ / c`. Vận tốc tương đối tính trong ECEF: `v_ECEF = R·v_TEME − ω_E × r_ECEF` (**quên số hạng ω×r là lỗi kinh điển**: vệ tinh GEO có vận tốc quán tính ~3,07 km/s, nhưng nhìn từ IU chỉ phần chiếu lên đường ngắm mới thành range-rate giả, ≈ 0,22 km/s, tương đương Doppler giả ~6 kHz ở X-band, trong khi giá trị đúng < 20 Hz).
6. **Búp sóng ăng-ten**: `θ_3dB ≈ 70 λ/D` → liên hệ sai số trỏ với tổn hao trỏ: `L ≈ 12·(Δθ/θ_3dB)² dB`.

Tài liệu tham khảo cốt lõi (IEEE style):
- Hoots & Roehrich, *Spacetrack Report No. 3* (1980).
- Vallado, Crawford, Hujsak, Kelso, *"Revisiting Spacetrack Report #3"*, AIAA 2006-6753.
- Vallado, *Fundamentals of Astrodynamics and Applications*.
- Montenbruck & Gill, *Satellite Orbits*.
- Kelso (2007), *Validation of SGP4 and IS-GPS-200D against GPS precision ephemerides*.
- Flohrer, Krag, Klinkrad (2008), *Assessment and categorization of TLE orbit errors*.
- Tài liệu SatNOGS Network API, CelesTrak GP documentation, skyfield, bài giảng PH035IU Lecture 1–3.

---

## 4. Từng work package: phương pháp, kết quả mong đợi, kiểm chứng

### 4.1 WP1 – Dữ liệu TLE
**Làm:**
- Tải từ CelesTrak GP API (`https://celestrak.org/NORAD/elements/gp.php?CATNR=<id>&FORMAT=tle`), lưu file thô vào repo.
- Sinh `data/manifest.csv`: tên, NORAD ID, loại quỹ đạo, a, e, i, chu kỳ, perigee/apogee, **epoch TLE**, tuổi TLE lúc phân tích, URL, thời điểm tải (UTC).
- CelesTrak chặn tải lặp lại cùng dữ liệu trong khoảng 2 giờ → code phải **cache**, không tải lại mỗi lần chạy.

**Kiểm tra nhanh (đưa vào báo cáo):** chu kỳ tính từ mean motion có khớp loại quỹ đạo không (ISS ~92 phút, GPS ~718 phút, GEO ~1436 phút).

**Hình/bảng:** Bảng 20+ vệ tinh (phụ lục) + biểu đồ phân tán *độ cao perigee vs độ nghiêng* tô màu theo loại quỹ đạo.

### 4.2 WP2 – SGP4, chuỗi hệ tọa độ và Kepler 2 vật
**Làm:**
1. SGP4 bằng thư viện `sgp4` (được phép, đề có liệt kê). **Tự viết** chuỗi TEME→ECEF→ENU→Az/El/Range.
2. **Kepler 2 vật tự viết** (giải phương trình Kepler bằng Newton). Khởi tạo **công bằng**: lấy *vector trạng thái r, v của SGP4 tại epoch* → đổi sang phần tử tức thời → truyền theo Kepler. (Nếu khởi tạo trực tiếp từ phần tử TLE trung bình thì sai lệch đã vài km ngay tại t=0. Nên vẽ cả hai cách để minh họa điểm lý thuyết này.)
3. Vẽ `|r_Kepler − r_SGP4|` theo thời gian từ 0 đến 7 ngày, cho 1 vệ tinh mỗi loại quỹ đạo, tách theo thành phần **R/I/C** (radial / in-track / cross-track).

**Kết quả mong đợi & cách giải thích:**
- LEO/VLEO: sai số tăng nhanh, chủ yếu theo **in-track** và **cross-track** (do dịch nút J2). Kiểm tra: độ lệch RAAN giữa 2 mô hình sau 1 ngày phải xấp xỉ giá trị `dΩ/dt` theo công thức J2 → đây là **kiểm chứng định lượng với lý thuyết**.
- VLEO: có thêm thành phần do lực cản (B*).
- GEO/MEO: sai số tăng chậm hơn nhiều (J2 yếu ở độ cao lớn).
- Kết luận cần có: "Kepler dùng được trong bao lâu cho từng loại quỹ đạo nếu ngưỡng là X km (hoặc HPBW/2)?"

**Kiểm chứng chuỗi hệ tọa độ:** so Az/El/Range tự tính với `skyfield` trên lưới thời gian ở cả 20 vệ tinh → vẽ histogram sai lệch. Kỳ vọng sai lệch rất nhỏ (cỡ ≪ 0.01°, vài chục mét). Phần còn lại giải thích bằng việc bỏ qua chuyển động cực / khác mô hình GMST.

**Kiểm tra nhanh:** VINASAT-1 nhìn từ IU phải cho **El ≈ 58°, Az ≈ 112°** (tính tay bằng công thức look-angle GEO ở Lecture 3) và gần như không đổi theo thời gian.

### 4.3 WP3 – Lịch pass 7 ngày + Doppler
**Làm:**
- Thuật toán tìm pass **tự viết**: quét thô (bước 30 s cho LEO, lớn hơn cho MEO) tìm chỗ `El − 10°` đổi dấu → tinh chỉnh AOS/LOS bằng root-finding (Brent) → tìm max-El bằng tối ưu 1 chiều (hoặc tìm điểm ρ̇ = 0, cũng chính là TCA).
- Mỗi pass ghi: AOS, TCA, LOS (UTC và giờ VN), max El, Az tại AOS/TCA/LOS, thời lượng, ρ̇ min/max, **f_D min/max và Doppler rate max (Hz/s) tại 437 MHz / 2.2 GHz / 8.2 GHz**.
- GEO: không có "pass" → ghi "luôn nhìn thấy" kèm Az/El cố định và Doppler còn lại (gần 0). MEO: pass kéo dài nhiều giờ.

**Kết quả mong đợi (để tự kiểm tra):**
- ISS: vài pass/ngày trên 10°, mỗi pass ≤ ~6–7 phút.
- Doppler cực đại LEO (|ρ̇| ~ 6–7 km/s gần chân trời): **~±10 kHz (UHF), ~±48 kHz (S), ~±180 kHz (X)**. Doppler tỉ lệ thuận với f₀, đây là một điểm thảo luận: X-band cần bù Doppler nhiều nhất.
- Doppler rate lớn nhất tại TCA của pass cao. Pass càng cao thì đường cong Doppler càng dốc.

**Kiểm chứng:** AOS/LOS/max-El so với `skyfield.find_events` → kỳ vọng lệch ≤ ~1–2 s và ≤ 0.01°. Thêm bảng thống kê sai lệch.

**Hình:**
- Biểu đồ Gantt các pass 7 ngày của toàn bộ vệ tinh (trục y = vệ tinh, tô màu theo max El).
- Sky plot (polar Az/El) các pass của ISS và VNREDSat-1.
- Ground track 1 ngày trên bản đồ thế giới + điểm IU + **vòng tầm nhìn 10°** (của ISS và VNREDSat-1).
- Đường cong Doppler 3 băng cho 1 pass cao và 1 pass thấp (so sánh độ dốc).
- Histogram max El / thời lượng pass theo loại quỹ đạo.

**Sản phẩm:** `outputs/pass_schedule_7d.csv` (đây chính là "tool" mà đề yêu cầu) + CLI: `python -m iupass predict --norad 25544 --days 7`.

### 4.4 WP4 – Suy giảm độ chính xác theo tuổi TLE ⭐ (phần trả lời câu hỏi chính)
**Dữ liệu:** cần TLE **cũ** → CelesTrak chỉ có TLE hiện tại, nên phải dùng **Space-Track** (tài khoản miễn phí, class `gp_history`).
→ **Đăng ký Space-Track ngay hôm nay (ngày 1)**, vì có thể phải chờ duyệt.
**Phương án dự phòng:** nếu chưa có tài khoản thì bắt đầu tự lưu TLE mỗi ngày từ ngày 1 (đến ngày 4 đã có TLE 1 và 3 ngày tuổi). Tuổi 7 ngày lúc đó ghi rõ là hạn chế, hoặc lấy từ nguồn lưu trữ khác có ghi nguồn.

**Phương pháp:**
1. Với mỗi vệ tinh (≥4: 1 VLEO, 1 LEO, 1 MEO, 1 GEO; thêm vệ tinh thì càng tốt): TLE **tham chiếu** = TLE mới nhất (epoch t_ref). TLE cũ = TLE có epoch gần nhất với t_ref − 1, − 3, − 7 ngày.
2. Truyền các TLE tới **cùng các thời điểm** trong cửa sổ quanh t_ref (vd. t_ref ± 12 h, vì đây là vùng TLE tham chiếu đáng tin nhất).
3. Tính **sai số trỏ góc** nhìn từ IU: góc giữa 2 hướng nhìn (dùng công thức góc trên mặt cầu, không trừ thẳng Az/El), chỉ xét lúc vệ tinh trên mask. Kèm sai số vị trí theo R/I/C.
4. Thêm (dễ làm): **sai số Doppler** `Δf_D = f₀·Δρ̇/c` ở X-band theo tuổi TLE.

**Kết quả mong đợi & cách giải thích:**
- Sai số chủ yếu theo **in-track** (sai thời điểm), tăng phi tuyến theo tuổi TLE (do lực cản mô hình hóa không đúng). VLEO tệ nhất, GEO tốt nhất về góc.
- Đổi sang sai số thời gian: `Δt ≈ Δs_in-track / v` (≈ 7.5 km ↔ 1 s với LEO). Đây là cầu nối với WP5.
- **Hình kết luận** (hình quan trọng nhất của báo cáo): sai số trỏ cực đại theo tuổi TLE (1/3/7 ngày), có kẻ **ngang các đường HPBW/2** của UHF / S / X → đọc thẳng ra: *"Với X-band 2.4 m, TLE quá N ngày thì không bám được VLEO/LEO"*.
- Tự nói rõ hạn chế: TLE "mới" không phải chân lý (bản thân đã sai ~1 km). Hướng phát triển: dùng IGS SP3 cho vệ tinh GPS làm chuẩn (theo Kelso 2007).

### 4.5 WP5 – Đối chiếu với SatNOGS
**Dữ liệu:** SatNOGS Network API `https://network.satnogs.org/api/observations/?satellite__norad_cat_id=<id>&status=good` (+ lọc theo `ground_station`). Mỗi quan trắc có: thời điểm bắt đầu/kết thúc, tọa độ trạm, TLE đã dùng, **ảnh waterfall** (tín hiệu thực đo được).

**Chọn trạm:** truy vấn danh sách trạm, lấy trạm **online gần TP.HCM nhất** (Việt Nam nếu có, nếu không thì Thái Lan / Malaysia / Singapore / Philippines). Ghi khoảng cách tới IU. Chọn 1–2 vệ tinh có ≥5–15 quan trắc "good" tại trạm đó.

**Bẫy học thuật cần nói rõ (sẽ được điểm "critical analysis"):** cửa sổ start/end và max elevation trong metadata SatNOGS **là giá trị dự đoán** do SatNOGS lập lịch, không phải giá trị đo. So sánh với chúng chỉ kiểm tra được "hai bộ dự đoán có khớp nhau không". **Phép đo thực sự nằm trong waterfall.**

**Phương pháp 2 tầng:**
1. *Tầng 1 (nhanh, nhiều quan trắc):* dùng **tọa độ trạm SatNOGS** + TLE cùng thời điểm (lấy theo epoch gần nhất từ Space-Track, hoặc chính TLE ghi trong quan trắc) → tool của nhóm dự đoán AOS/LOS/max-El → so với cửa sổ của SatNOGS. Vẽ scatter dự đoán vs SatNOGS + bảng sai lệch.
2. *Tầng 2 (đo thật, 1–2 pass – phần "highlight"):* từ waterfall, xác định (a) thời điểm tín hiệu xuất hiện/biến mất, và (b) **thời điểm Doppler đổi dấu = TCA đo được**. Chồng đường cong Doppler dự đoán (từ ρ̇ của nhóm) lên waterfall → khớp hình dạng là bằng chứng rất thuyết phục. ΔTCA (s) × v → sai số in-track (km), so với kết quả WP4.
   - Ghi chú: tín hiệu xuất hiện muộn hơn AOS hình học là bình thường (che chắn, ngưỡng SNR, độ lợi ăng-ten thấp ở góc thấp) → giải thích, đừng "sửa" cho khớp.

**Hình:** waterfall có đường Doppler dự đoán chồng lên; bảng/scatter sai lệch AOS/LOS/TCA.

---

## 5. Kiến trúc repo (để giao cho Claude Code)

```
iu-pass-predictor/
├─ README.md            # cài đặt, 1 lệnh tái lập, bảng "hình nào ← script nào"
├─ requirements.txt     # sgp4, skyfield, numpy, pandas, matplotlib, requests, scipy, cartopy (tùy chọn)
├─ config.yaml          # tọa độ IU, mask, danh sách NORAD, tần số, ăng-ten, cửa sổ thời gian
├─ run_all.py           # chạy tất cả → tạo lại mọi hình/bảng trong báo cáo
├─ data/
│  ├─ raw/              # TLE snapshot, TLE lịch sử, JSON SatNOGS, waterfall PNG (đã commit)
│  └─ manifest.csv      # nguồn gốc: URL, thời điểm tải, epoch
├─ iupass/
│  ├─ fetch.py          # CelesTrak / Space-Track / SatNOGS (có cache)
│  ├─ frames.py         # TEME→ECEF→ENU, geodetic (TỰ VIẾT)
│  ├─ kepler.py         # propagator 2 vật (TỰ VIẾT)
│  ├─ passes.py         # tìm pass + Doppler (TỰ VIẾT)
│  ├─ tle_age.py        # WP4
│  ├─ satnogs.py        # WP5
│  ├─ plots.py
│  └─ cli.py
├─ tests/               # vài test then chốt: frames vs skyfield, pass vs find_events, GEO Doppler≈0, chu kỳ
├─ outputs/figures/ , outputs/tables/
└─ demo/                # script tạo video/ảnh demo
```

**Câu lệnh gợi ý cho Claude Code** (giao lần lượt, mỗi lệnh xong thì chạy thử luôn):
1. "Tạo skeleton repo như PROJECT1_PLAN.md mục 5, config.yaml với tọa độ IU và danh sách vệ tinh mục 2.2; viết fetch.py tải TLE CelesTrak có cache và ghi manifest.csv."
2. "Viết frames.py (TEME→ECEF qua GMST, WGS-84, ENU, Az/El/Range, ρ̇ có số hạng ω×r) và test so với skyfield cho mọi vệ tinh; xuất histogram sai lệch."
3. "Viết kepler.py khởi tạo từ state SGP4 tại epoch; vẽ sai số RIC 0–7 ngày cho 1 vệ tinh mỗi loại; so ΔRAAN sau 1 ngày với công thức J2."
4. "Viết passes.py: tìm pass mask 10° bằng quét thô + Brent, Doppler 3 băng, xuất pass_schedule_7d.csv, so với skyfield.find_events; vẽ Gantt, sky plot, ground track + vòng tầm nhìn, đường cong Doppler."
5. "Viết tle_age.py lấy gp_history từ Space-Track (tài khoản đọc từ biến môi trường, không commit), tính sai số trỏ góc + RIC cho TLE 1/3/7 ngày, vẽ hình có kẻ đường HPBW/2 cho UHF/S/X."
6. "Viết satnogs.py: tìm trạm gần IU nhất, lấy quan trắc good, so cửa sổ dự đoán; với 1–2 quan trắc, tải waterfall và chồng đường cong Doppler dự đoán lên."
7. "Viết run_all.py + README (bảng hình ↔ script) + demo/animate_pass.py xuất MP4."

> ⚠️ Không commit mật khẩu Space-Track: dùng file `.env` hoặc biến môi trường, và thêm `.env` vào `.gitignore`.

---

## 6. Lịch RÚT GỌN: xử lý dữ liệu xong trong 3 ngày (D1–D3), D4–D7 viết báo cáo

**Nguyên tắc:**
- **Code freeze cuối D3 (Thứ Ba 08/12).** Sau mốc này chỉ sửa lỗi, không thêm tính năng. Mọi hình/bảng phải sinh lại được bằng `python run_all.py`.
- **Báo cáo bắt đầu ngay từ D1** với các phần không phụ thuộc kết quả: Ch.2 lý thuyết, Ch.3 dữ liệu & phương pháp, Ch.4 kiến trúc.
- **1 người điều khiển Claude Code (A).** 2 người còn lại vừa viết, vừa kiểm tra số liệu ngay khi có hình (so với "kết quả mong đợi" ở mục 4).
- Mỗi prompt chạy xong → kiểm tra nhanh → `git commit` + `git push`, rồi mới chạy prompt tiếp.

**Phân vai** (để Appendix B cụ thể; vấn đáp có thể hỏi bất kỳ ai về bất kỳ phần nào):
- **A – Quỹ đạo & hệ tọa độ + điều khiển Claude Code:** WP1, WP2; viết mục kết quả 5.1–5.2.
- **B – Pass & Doppler + demo:** WP3, video demo; viết Ch.2 (lý thuyết) và mục 5.3.
- **C – Kiểm chứng:** WP4, WP5; viết Ch.3 (dữ liệu), mục 5.4–5.5, Ch.6.

| Ngày | Claude Code (A) | Viết báo cáo / kiểm tra (B, C) |
|---|---|---|
| **D1 – CN 06/12** (chiều–tối) | Prompt ngày 1 (đang chạy) → **Prompt P1** | B: Ch.2 lý thuyết · C: Ch.3.1 nguồn dữ liệu, ghi URL + ngày tải |
| **D2 – T2 07/12** | **Prompt P2** (Kepler, pass, Doppler, lịch 7 ngày) | B: kiểm tra số liệu kỳ vọng (ISS ~92 phút; VINASAT El ≈ 58°/Az ≈ 112°; Doppler ~±10/48/180 kHz) · C: Ch.3.2–3.3, Ch.4 |
| **D3 – T3 08/12** | **Prompt P3** (tuổi TLE, SatNOGS, run_all, README, video) → **CODE FREEZE** | A: clone repo vào thư mục mới, chạy `run_all.py` kiểm tra · B, C: chọn hình cho báo cáo |
| **D4 – T4 09/12** | — | Ch.5 kết quả & kiểm chứng (mỗi người viết phần WP của mình) |
| **D5 – T5 10/12** | (chỉ sửa lỗi nếu cần) | Ch.6 thảo luận, Ch.1, Ch.7, abstract, phụ lục, bảng đóng góp, tuyên bố AI |
| **D6 – T6 11/12** | — | Bản nháp hoàn chỉnh; đọc chéo; kiểm tra mọi hình có caption + 1 câu giải thích; tập vấn đáp (mục 9) |
| **D7 – T7 12/12** | — | Sửa cuối, xuất PDF, nộp report + ảnh/video demo + link repo |

Nếu D3 không kịp: cắt theo thứ tự ở mục 10. **Không lùi code freeze quá sáng D4.**

### 6.1 Prompt pack cho Claude Code (chạy theo thứ tự)

**P1 – chạy tiếp sau prompt ngày 1, tối D1:**
```
Đọc PROJECT1_PLAN.md (mục 4.1, 4.2, 4.4, 4.5). Tiếp tục:
1. Hoàn tất manifest.csv cho 20+ vệ tinh, đủ 4 loại quỹ đạo; in bảng kiểm tra chu kỳ.
2. Chọn tập vệ tinh cho WP4: ISS, VNREDSat-1, 1 vệ tinh VLEO khác, 1 GPS, VINASAT-1 (thêm 1–2 nếu dễ). Tải MỘT LẦN từ Space-Track gp_history TLE 10 ngày gần nhất của các vệ tinh này, lưu data/raw/spacetrack/, ghi vào manifest. Tôn trọng giới hạn truy vấn.
3. SatNOGS: chọn trạm online gần IU nhất có nhiều quan trắc good của 1–2 vệ tinh trong danh sách; tải metadata 10–15 quan trắc good gần nhất + ảnh waterfall của 3 quan trắc có max elevation cao nhất vào data/raw/satnogs/. Xuất outputs/tables/satnogs_candidates.csv.
4. Hoàn thiện iupass/frames.py (TEME→ECEF qua GMST, WGS-84, ENU, Az/El/Range, range-rate có số hạng ω×r) + test so với skyfield cho mọi vệ tinh; xuất histogram sai lệch Az/El/Range vào outputs/figures/.
5. Unit test: GEO Doppler ≈ 0; look angle VINASAT-1 từ IU ≈ El 58°, Az 112°.
Báo kết quả ngắn gọn, kèm các số liệu chính.
```

**P2 – D2:**
```
Đọc PROJECT1_PLAN.md (mục 4.2, 4.3). Làm:
1. iupass/kepler.py: propagator 2 vật tự viết (Newton cho phương trình Kepler), khởi tạo từ state SGP4 tại epoch; vẽ thêm trường hợp khởi tạo từ phần tử TLE trung bình để so sánh. Sai số RIC 0–7 ngày cho 1 vệ tinh mỗi loại quỹ đạo; so ΔRAAN sau 1 ngày với công thức J2. Xuất hình + bảng.
2. iupass/passes.py: tìm pass mask 10° (quét thô + Brent, max-El/TCA), Doppler + Doppler rate tại 437 MHz / 2.2 GHz / 8.2 GHz; lịch 7 ngày cho mọi vệ tinh → outputs/tables/pass_schedule_7d.csv (giờ UTC và giờ VN); GEO ghi "luôn nhìn thấy".
3. Kiểm chứng pass với skyfield find_events → bảng sai lệch AOS/LOS/max-El.
4. Hình: Gantt 7 ngày, sky plot ISS + VNREDSat-1, ground track 1 ngày + vòng tầm nhìn 10°, đường Doppler 3 băng (pass cao vs pass thấp), histogram max-El/thời lượng theo loại quỹ đạo.
5. CLI: python -m iupass predict --norad 25544 --days 7.
Mỗi hình kèm 1 câu "người đọc cần chú ý gì" in ra console (dùng cho caption). Báo kết quả ngắn gọn.
```

**P3 – D3:**
```
Đọc PROJECT1_PLAN.md (mục 4.4, 4.5, 8). Làm:
1. iupass/tle_age.py: với tập WP4, lấy TLE tuổi ~1/3/7 ngày so với TLE mới nhất; truyền tới cùng thời điểm trong t_ref ± 12 h; tính sai số trỏ góc từ IU (góc trên mặt cầu, chỉ khi El > 10°), sai số RIC, sai số Doppler X-band. Hình chính: sai số trỏ cực đại theo tuổi TLE, có kẻ ngang HPBW/2 của UHF/S/X (mục 2.1). Xuất bảng.
2. iupass/satnogs.py: tầng 1 – dự đoán AOS/LOS/max-El bằng tọa độ trạm SatNOGS + TLE gần thời điểm quan trắc, so với metadata (scatter + bảng). Tầng 2 – với 1–2 waterfall, chồng đường cong Doppler dự đoán lên ảnh; ước lượng TCA đo được, quy ra sai số in-track.
3. run_all.py chạy toàn bộ pipeline chỉ từ data/raw (không tải lại), sinh mọi hình/bảng. README: cài đặt, 1 lệnh tái lập, bảng hình ↔ script, nguồn dữ liệu.
4. demo/animate_pass.py: video MP4 60–90 s một pass ISS qua IU (bản đồ + sky plot + Doppler 3 băng, giờ VN) → outputs/demo/.
5. Chạy run_all.py từ đầu để xác nhận. Liệt kê toàn bộ hình/bảng đã tạo kèm 1 câu diễn giải mỗi hình.
```

---

## 7. Dàn ý báo cáo (theo template; ~25–30 trang theo đề, hoặc theo số trang GV đã chốt)

| Mục | Trang | Nội dung chính |
|---|---|---|
| Trang bìa, Cam kết, **Tuyên bố dùng AI**, Abstract | 2 | Abstract nêu câu hỏi + con số kết luận chính |
| 1. Introduction & objectives | 2 | Câu hỏi nghiên cứu; 5 mục tiêu ↔ 5 WP |
| 2. Background theory | 6–7 | Mục 3 ở trên, dẫn chiếu Lecture 1–3 |
| 3. Data & methodology | 4 | CelesTrak, Space-Track, SatNOGS (URL + ngày tải), tiền xử lý, sơ đồ pipeline |
| 4. Implementation | 3 | Kiến trúc repo, thuật toán tìm pass, cách chạy |
| 5. Results & validation | 8–9 | 5.1 Hệ tọa độ vs skyfield · 5.2 Kepler vs SGP4 · 5.3 Lịch pass & Doppler · 5.4 Tuổi TLE · 5.5 SatNOGS |
| 6. Discussion, limitations, errors | 2–3 | TLE ref ≠ chân lý; metadata SatNOGS là dự đoán; bỏ qua polar motion; khí quyển/khúc xạ; ngưỡng HPBW giả định |
| 7. Conclusions & future work | 1 | Trả lời câu hỏi bằng con số; SP3, RTL-SDR, mô hình khúc xạ |
| References (IEEE) | 1 | |
| App. A: bảng 20+ vệ tinh + manifest · App. B: **bảng đóng góp cụ thể** · App. C: trích code | 2–3 | |

**Quy tắc mỗi hình:** caption đầy đủ + **1 câu "người đọc cần chú ý điều gì"** ngay dưới hoặc trong đoạn văn (đề nói rõ nếu thiếu sẽ bị trừ điểm).

**Mẫu tuyên bố AI:** *"Generative AI (Claude, Anthropic) was used to assist in writing Python code and structuring the report. All algorithms were specified by the group, every line of code was reviewed, and every member can explain it. All data, results and interpretations were produced and verified by the group."* (Sửa cho đúng với thực tế.)

---

## 8. Ảnh & video demo

**Video chính (60–90 s, MP4, matplotlib animation + ffmpeg):** "Một pass ISS (hoặc VNREDSat-1) qua IU"
- Panel trái: bản đồ thế giới, ground track chạy, điểm IU, vòng tầm nhìn 10°, vệ tinh đổi màu khi vào vùng nhìn thấy.
- Panel phải trên: sky plot polar, vệ tinh di chuyển trên bầu trời IU.
- Panel phải dưới: Doppler UHF/S/X theo thời gian, con trỏ chạy theo; tiêu đề hiển thị giờ VN + Az/El/Range hiện tại.

**Video phụ (30 s, tùy chọn):** quay màn hình chạy `python run_all.py` → các hình được tạo lại + mở `pass_schedule_7d.csv`. Video này là bằng chứng tái lập (10 điểm code).

**Bộ ảnh demo (chọn 6 ảnh mạnh nhất):** Gantt 7 ngày · ground track + vòng tầm nhìn · đường Doppler 3 băng · sai số Kepler vs SGP4 · **tuổi TLE vs HPBW/2** · waterfall SatNOGS có đường Doppler dự đoán chồng lên.

---

## 9. Chuẩn bị vấn đáp (mỗi người phải trả lời được)

1. Vì sao không đưa thẳng phần tử TLE vào propagator Kepler?
2. TEME là gì, khác ECEF ở đâu? Vì sao cần GMST?
3. Vì sao GEO có Doppler ≈ 0 mà nếu quên ω×r lại ra range-rate giả ≈ 0,22 km/s (không phải 3,07 km/s)?
4. Vì sao Doppler ở X-band lớn hơn UHF? Doppler rate lớn nhất ở đâu trong pass?
5. Vì sao sai số TLE chủ yếu theo in-track? Vì sao VLEO tệ nhất?
6. Max elevation trong metadata SatNOGS có phải số đo không? Vậy nhóm đo được gì thật?
7. Nếu chỉ có TLE 7 ngày tuổi thì trạm X-band 2.4 m có bám được ISS không? (đọc từ hình WP4)
8. Ngưỡng HPBW/2 xuất phát từ đâu? Mất bao nhiêu dB?
9. Thuật toán tìm AOS/LOS hoạt động thế nào? Bước quét thô quá lớn thì có rủi ro gì? (bỏ sót pass thấp)
10. Nhóm dùng AI ở đâu, và kiểm tra lại kết quả AI viết bằng cách nào?

---

## 10. Rủi ro & phương án dự phòng

| Rủi ro | Dự phòng |
|---|---|
| Space-Track duyệt tài khoản chậm | Tự lưu TLE mỗi ngày từ D1; ghi rõ hạn chế; dùng tuổi 1/3 ngày + tuổi lớn nhất đang có |
| Không có trạm SatNOGS gần / ít quan trắc good | Mở rộng bán kính tìm (Đông Nam Á); đổi vệ tinh WP5 sang vệ tinh có nhiều quan trắc nhất (vd. ISS hoặc cubesat có beacon mạnh) |
| Waterfall khó đọc | Chọn pass có max El cao, tín hiệu rõ; đọc TCA thủ công trên 1–2 pass là đủ |
| Lệch nhỏ khó giải thích giữa code tự viết và skyfield | Đây là *điểm cộng*: ghi số liệu, nêu nguyên nhân (polar motion, mô hình GMST, ΔUT1), không cần ép bằng 0 |
| CelesTrak chặn do tải lặp | Cache + dùng snapshot đã commit |
| Không đủ thời gian | Thứ tự hy sinh: video phụ → WP5 tầng 2 cho pass thứ 2 → số vệ tinh trong WP4 (giữ tối thiểu 4) → hình phụ. **Không cắt** kiểm chứng hay manifest dữ liệu |

---

### Checklist nộp bài
- [ ] Báo cáo đúng template, đủ 7 chương + phụ lục, tuyên bố AI, bảng đóng góp cụ thể có chữ ký
- [ ] Mỗi hình có caption + 1 câu giải thích
- [ ] Repo: README, `run_all.py` chạy sạch, dữ liệu thô đã commit, manifest đầy đủ URL/ngày tải/epoch
- [ ] Video demo MP4 + bộ ảnh demo
- [ ] Slide (nếu GV yêu cầu); mỗi thành viên có phần trình bày
- [ ] Đã xác nhận lại: tọa độ IU, NORAD ID, tần số dùng trong báo cáo
