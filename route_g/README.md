# Route G — Relational time and the common-spectrum comparison

Created: 2026-09-22. Separate research branch, explicitly requested by the user.

Route G 回到「同一內部結構，產生不同能譜與可見性」的構想。它不把 Spin(10) 的表示維度
當成額外時空，也不把轉換座標誤認為轉換粒子質量。
Route F 的四維 P54 模型與先前計算保留不動；Route G 尚未導出或取代它。

## G-R17 允許兩個循環滑動後，出口是否還認得順序？（2026-11-28）

**仍有差異。** 在同一總能量、接觸耦合與入射通量製備下，只反轉 B，
不讀取任何內部終態，穿透率從 **67.80585% 升至 68.60273%**。兩個循環各自
都能在碰撞前、中、後向兩個方向移動。當碰撞使內能改變，平動動能補上差額；
總能量沒有改變。若只保留內能不變的穿透事件，差異會反號。這是不能
把未讀出的事件當作不存在的具體例子。

關掉滑動會精確回到 G-R16 的 125/162、47/60；關掉接觸時，兩種順序
都完全穿透。這裡的結論限於選定的滑動作用、入射製備與不挑速度的讀出，
不代表已導出粒子質量或時間。G-R16 已先提交並推送至 `341abc9`。
G-R17 的 43 項檢查與 Route G 全套 30 支程式的 7,127 項檢查均通過。
[完整推導](tex/route_g_event_links.tex) · [數值驗證](output/gr17_slipping_cycles.md) · [roadmap](ROADMAP.md)。

## G-R16 兩個六事件循環的接觸散射（2026-11-28）

固定入射能量與局部耦合後，單獨反轉 B，平均穿透率從 **125/162** 變成
**47/60**，反射率等量下降。兩個物體在不同導軌上，出口由碰撞後的相對
運動方向判定。接觸能只取決於當下相遇的兩個事件是否都處於 1 態。
六個接觸位置的次序由相對位移決定，兩側各六個初始位置全部保留。

固定雙方同時為 1 的接觸次數為二，穿透率從 4/5 降至 29/40。
這項診斷顯示相同數目的局部障礙會因間距而有不同的穿透率。
二階弱耦合展開給出的方向差為零。這個模型的適用範圍是循環形狀固定、
相遇順序隨位移推進的彈性碰撞。控制器成本沿實作支線處理。
G-R16 的 32 項檢查與 Route G 全套 29 支程式的 7,082 項檢查均通過。
G-R15 已先提交並推送至 `77555ce`。
[完整推導](tex/route_g_event_links.tex) · [數值與精確分數](output/gr16_cycle_contact.md) · [roadmap](ROADMAP.md)。

## G-R15 激發交換產生事件記憶（2026-10-15）

**Hamiltonian 層級的記憶機制與完整聯合預測已完成；尚不是實際硬體認證。**
保留同一個探測作用 U(Q)，Q 同時包含兩個時鐘與閉環路徑。
持續存在的記憶量子位 M 與新到的儲備量子位 R，以
H_MR=hbar J(sigma+_M sigma-_R+h.c.) 交換激發；兩者能隙相同，總裸能量守恆。
全部初始占有率都是同一個 p，儲備態明定為無能量基底相干性的 tau_p。

由交互作用直接導出 kappa=cos²(J tau) 與 T=kappa I+(1-kappa) pi 1^T。
本次固定 J tau=pi/4，沒有做耦合掃描。p 本身不決定記憶強度：J tau 是明列的
新增微觀輸入，但所有探測器共享它，不各自 fit。獨立量測平均占有率及
lag-one covariance=p(1-p)kappa，即可先固定兩者，再檢驗全部聯合讀出。

在同一 p=1/2 下：

| 記憶規則 | 時鐘 A 可見度 | 時鐘 B 可見度 | 閉環 W |
|---|---:|---:|---:|
| 新事件極限 kappa=0 | .901221 | .649519 | −1/8 |
| 固定交換 kappa=1/2 | .820340 | .378886 | +11/32 |
| 完全保留 kappa=1 | .707107 | 0（相位不可讀） | 1 |

**記憶可提升閉環可見度，同時降低個別時鐘可見度。**
精確式 W=[3(1+kappa)²−4]/8 預測相位翻轉；翻轉點的可見度為零，不能賦予相位。
共同半速率仍只在可讀區間成立，且區間縮小。一般 p 並沒有被記憶機制修復成共同鐘速。
原 Gram 恆等式仍成立，但相關閉環已不等於三個邊際連結的乘積。

同一個 64 態模型保留兩鐘、路徑、記憶與兩個儲備量子位；全部 8 組 X/Y 設定、
每組 8 個結果均保留。在 p=1/4、kappa=1/2，聯合相干性
J=.466143377−.085629538i，不等於邊際乘積 .393127920−.206260097i。
另驗證：即使 p 相同，改成有相干性的儲備態也會改變結果，因此不能省略製備條件。

374/374 新檢查及 **7,048/7,048** 全部回歸檢查通過（28 支程式）。
G-R14 程式／卡／結果雜湊保持不變。依文件編輯流程保留舊推導、原位追加新條件，
目前 TeX 已通過內建編譯；既存匯出 PDF 仍只是 G-R14 快照，不包含此次追加內容。

此模型仍需外給事件順序、儲備供應與共同耦合；其可交換讀出可由古典二元 Markov
過程重現，不能據此主張時間必然來自量子性，也尚未導出物理秒或 Ei/Ed。
下一步優先獨立校準 p 與記憶相關，再測完整聯合表；另一方案是建立保護
p=1/2 的非極化儲備機制。控制器耗功不是這一步的前置條件。

[同一 TeX，第 6–9 節](tex/route_g_event_links.tex) · [固定記憶卡](data/EVENT_MEMORY_CARD.json) ·
[驗證結果](output/gr15_event_memory.md) · [完整聯合機率](output/gr15_event_memory.json) · [roadmap](ROADMAP.md).

## G-R14 同一事件規則的三種輸出（2026-10-15，前階段）

**最小模型與驗證已完成；一般情況的「共同平均進度＝共同鐘速」不成立。**
每個事件記錄為 sqrt(1-p)|0>+sqrt(p)|1>，共同作用規則為
U(Q)=exp(-i a Q tensor |1><1|)，固定 a=2pi/3。
Q 是時鐘或路徑探測器的指定生成元，多個探測器共同參與時使用 Q 的和。
唯一可變的響應參數是 p；同一函數 F_p(x)=1-p+p exp(-i x) 同時決定：

- 平均事件進度 N=p，以及實際時鐘分數速率 R_q=-arg F_p(aq)/(aq)。
- 三步閉環 W=F_p(a)^3 的相位。
- 時鐘相干性 F_p(aq)^n 與閉環可見度 |W|，不是另加阻尼公式。

固定兩個時鐘 q_A=1/4、q_B=1/2：

| p | 時鐘 A 分數速率 | 時鐘 B 分數速率 | 閉環相位 | 閉環可見度 |
|---:|---:|---:|---:|---:|
| 1/4 | .245642 | .231631 | −1.000420 rad | .289379 |
| 1/2 | .500000 | .500000 | pi | .125000 |
| 3/4 | .754358 | .768369 | +1.000420 rad | .289379 |

對一整段時鐘躍遷都成立的非平凡共同速率，只出現在 p=1/2 的可讀相位區間 |aq|<pi。
這時三事件後兩鐘可見度分別是 .901221 與 .649519；共同速率不等於共同相干性。
一般 p 只有小相位近似，不能用平均 N 冒充實際鐘速。平衡機率的物理來源仍未導出。

**新 insight 是事件記憶，而不是新增一個時間變慢函數。**
令 z=F_p(a)、r=|z|，同一組二態記錄的 Gram 矩陣給出
1−3r²+2r³cos(Phi)=0，直接限制閉環相位與可見度。
但若三步重用同一記錄，W 變成 F_p(3a)=1；p=1/2 時由「相位 pi、可見度 1/8」
變成「相位 0、可見度 1」。單次統計相同，跨事件關聯卻不同。
共同時鐘／閉環讀出還必須滿足 J=F_p(a(q+1))^3，不能把兩個邊際響應相乘。

223/223 新檢查及全部 **6,672/6,672** 回歸檢查通過（27 支程式）。
依文件編輯／PDF 檢查流程，五頁推導區分公設、定理與失敗條件，且逐頁檢視。
原 G-R9、G-R13 程式／卡／結果雜湊不變。這仍假設量子力學、事件順序、記錄供應
與共同耦合；不是原論文的無條件證明，也尚未推導 Ei、Ed、物理秒或粒子質量。
相干性損失可由完整逆幺正恢復；此處的可交換探測結果亦可由相關古典二元雜訊重現。

當時提出的事件記憶機制及同一 p 聯合讀出，現已由 G-R15 在 Hamiltonian 層級完成；若要求普遍共同鐘速，
另一方案是提出保護平衡事件的原理。不能分別 fit 速率、相位與可見度。
本次有限模型可收尾，控制器校準不列為上述研究的前置條件。

[完整 TeX，含後續 G-R15](tex/route_g_event_links.tex) · [G-R14 PDF 快照](output/pdf/route_g_event_links.pdf) ·
[固定規則卡](data/EVENT_LINK_CARD.json) · [數值驗證](output/gr14_event_links.md) ·
[roadmap](ROADMAP.md).

## Implementation side branch — G-R13 單一平滑脈衝與完整作功（2026-10-11）

先前 G-R12 的 checkpoint 是 `7d6d425`；以下 G-R13 工作已收錄於 `5e1d8f9`。
**固定模型下，可以同時維持製備保真度、降低末端殘留與正向供能；代價是較長時間及較大能量吞吐量。**
本次只測試一個 sin² 包絡，不搜尋或最佳化其他脈衝。

保留 gamma=.03、Delta=80、g_peak=.1 的完整 21 態模型，令 B(s)=f(s)B0，
補償必須是 f(s)² Vc0，而非 f(s) Vc0。保持同一峰值與有效面積 .625，
得到 T=50/3，即原 6.25 的 8/3 倍。此連續控制參數仍是輸入，不是湧現時間。

| 量（模型單位） | 突然開關 | 單一平滑脈衝 |
|---|---:|---:|
| 未後選製備保真度 | .996311117 | .998120722 |
| 終點高能態機率 | .003335852 | 5.02e-13 |
| 終點高能態能量 | .280211579 | 4.22e-11 |
| 控制器淨作功 | +.263536868 | −.003314374 |
| 分開計帳的正向供能 | .263585530 | .171251419 |
| 正反向作功絕對值總和 | .263634192 | .345817211 |
| 持續時間 | 6.25 | 16.6667 |

補償作功 **+.0348565906** 與中介耦合作功 **−.0381709643** 均完整保留，
合計等於系統與中介的總能量變化。負淨作功代表由已製備的輸入態回收能量，
不代表控制器、初態製備或記憶體重設免費。G-R11 的所有失敗分支與讀出反作用不變。

若用共同回收效率 eta 與固定耗功 p0 表示實際成本，優勢條件為
p0 < .008864075 + .016753645 eta；這只是模型判準，尚無硬體校準。
70 項新增檢查通過；26 個驗證程式共 **6,447/6,447** 項通過。
獨立幺正算法與 ODE 交叉驗證，沒有再調整物理參數。依文件編輯／PDF 檢查流程，
完整公式追加到原文件第 7–9 節；九頁 PDF 已編譯並逐頁檢查，保留可回溯性。

本次限定問題可收尾。其後選定的實際控制器作功校準仍缺硬體與資料，
現保留為實作支線；含能量／回返通道的自主觸發子也需另行指定。
不再自動增加脈衝掃描或讓這些實作條件阻塞 G-R14 主線。

[完整 TeX（含 G-R13 附錄）](tex/route_g_correlated_preparation.tex) ·
[PDF](output/pdf/route_g_correlated_preparation.pdf) ·
[固定脈衝卡](data/SMOOTH_SWITCHING_CARD.json) ·
[數值與能量帳](output/gr13_smooth_switching.md).

## G-R12 局域相關躍遷與中介能量帳（2026-10-09；前階段）

**局域製備構造與有限中介檢驗已完成；自主控制仍未導出。**
前一階段 G-R9–G-R11 與 Claude 的 G-R9b 已以 `bcdbfb1` commit 並 push。
本階段保留原 Hamiltonian，明列新增 C=i[K,D]/sqrt(2)：D 偵測兩副本是否位於同一節點，
K 是新增的零通量鄰點跳躍。C 只在局域接觸邊上作用，保留共同平移與交換對稱，
但不屬於原本的密度—密度接觸族。因而 G-R9b 的 2/3 製備限制不能歸因於平移對稱本身。

固定繼承的 g=0.1、alpha=0.25，所有測試都用同一個 25-update 脈衝，沒有逐點最佳化。
保留原接觸 gamma=0.09、0.03、0.01 後，完整九態製備保真度分別為
0.997141、0.999601、0.999875。這需要外加控制；並非原作用量自己突破守恆限制。
原 G-R11 讀出的成功率可提升至該保真度，其 57/82 與 25/82 的讀出反作用仍保留。

**物理成本不能只由高保真度判定。** 以 12 個局域輔助態完成 21 態中介模型後，
消去中介同時產生 gC 與 leading Stark 項 −sqrt(2)g(I+D)。明列補償後，
gamma=0.03、Delta=80 的完整未後選保真度為 0.996311；仍有約 0.334% 中介殘留，
其能量為 0.2802（模型單位），控制器淨作功為 +0.2635。
這不能用直接有效脈衝的 −0.003331 取代。所有輔助出口、補償與切換作功都已計入。

新增 **189/189** 項檢查；25 個驗證程式共 **6,375/6,375** 項通過。
六頁 TeX 已在內建編輯器編譯，PDF 逐頁檢查；G-R9b／G-R11 程式、卡與結果雜湊保持不變。
純量參數、粒子質量、Ed 律與 Route-F 門檻均未變更。

當時提出的單一平滑開關測試已由 G-R13 在固定中介模型中完成；實際控制器仍未指定。
若目標是自主事件，則改用有明確能量與回返分支的通過式觸發子。
局域算符存在性的問題可在此收尾，不再增加無關掃描或把高保真度等同時間湧現。

[PDF（原六頁＋G-R13 附錄）](output/pdf/route_g_correlated_preparation.pdf) ·
[完整 TeX](tex/route_g_correlated_preparation.tex) ·
[固定假設卡](data/CORRELATED_PREPARATION_CARD.json) ·
[驗證與能量帳](output/gr12_correlated_preparation.md).

## G-R11 一次製備與一次相對相位紀錄（2026-10-09）

**能量相容的有限量測模型已完成；自主觸發與保存機制仍未導出。**
保留 G-R10 的完整系統作用量，明列新增的集體系統—記憶體耦合。
已構造 72 維幺正矩陣，與完整系統 Hamiltonian 對易；八態記憶體
分別保存「空白、失敗、六個可能的相對相位」。空白不冒充失敗，也不丟掉未成功分支。
原 49 個能量不變聯合效果，在暗子空間可精確壓縮成相對相位讀出；
共同相位原點不攜帶暗態資訊。這不是 A、B 各自的相位量測或絕對時間戳。

成功機率 2/3、失敗 1/3；全體結果保持完整能量分布，而非只守住平均值。
但成功讀出不是無損：忽略相對結果後，暗態變成
(57/82)|Dplus><Dplus|+(25/82)|Dminus><Dminus|。係數由七次 Chebyshev
多項式的精確根和導出，沒有小數 fitting。

**重要物理界線：能量守恆不會自動讓紀錄留下。** 脈衝面積 pi/2 寫入；
若同一交互作用繼續至 pi，記憶體回到空白。保存需要明列的停止耦合與隔離。
此相對讀出不需要外部能量—時間相位非對稱資源，但集體控制、純空白與脈衝控制
仍是輸入，不是從舊頂點接觸自然導出。尚未證明不可逆性、時間箭頭或硬體壽命。

120 項新檢查通過；包含既有 G-R9b 側支的 24 個驗證程式共 **6,184/6,184** 項通過。
五頁推導已在內建編輯器編譯，匯出 PDF 並逐頁視覺檢查；G-R10 程式／卡／結果雜湊不變。
使用既有文件編輯與 PDF 檢查流程保存這一階段，沒有新增抽象前置關卡。

下一步有兩個清楚選擇：保留為含外加控制的有效關係式時鐘，於此收尾；
若仍要自主事件生成，選一個實際觸發／自動脫離機制，連同其能量、回返與紀錄一起算。
可優先測試單次通過接觸區的觸發子，但不能把它的運動次序或不回返條件說成已導出的時間。
Route-F、質量、度規與普遍 Ed 時間律均不 promotion。

[五頁 PDF](output/pdf/route_g_preparation_record.pdf) ·
[完整 TeX](tex/route_g_preparation_record.tex) ·
[固定假設卡](data/PREPARATION_RECORD_CARD.json) ·
[驗證結果](output/gr11_preparation_record.md).

## G-R10 all-channel relational readout — preceding checkpoint (2026-10-09)

**完整接觸作用下的條件式時鐘已證明；自然製備與事件紀錄未完成。**
沒有刪掉第三通道，也沒有改動 G-R9 的接觸作用。三通道相消形成
Dplus=(|0,2>−2|1,1>+|2,0>)/sqrt(6)，它是完整九態模型的精確定常暗態。
對固定的七結果相位 POVM，A 的各讀數機率均為 1/7；以其相位 phi 作條件，
B 滿足 rho(B|phi)=exp(i N_B phi) rho(B|0) exp(−i N_B phi)。
這個關係不含更新編號 n，但仍是假設量子運動學、張量分解與讀出規則的
有限條件式模型，不是物理秒、時間箭頭或粒子質量的推導。

**關鍵限制：存在不等於自然產生。** 原始 |1,1> 的暗態權重只有 2/3，
且受同一作用嚴格守恆，所以不能靠既有幺正演化純化成 Dplus。
把未知更新數以明列的均勻長時間平均處理，會得到定常混態，但在有限耦合下
不嚴格服從自由能隙的剛性時鐘軌道；完整條件式方程保留跨相位接觸項。
忽略 A 的讀出必須加總全部結果，不能只留下看似符合預期的出口。

151 項新檢查通過；22 個驗證程式共 5,474 項檢查全部通過。
五頁推導已編譯並逐頁檢查。當時提出的下一個物理問題是「一次製備＋一次記錄」能否在交代
能量、相位參考與未成功結果後仍實現上述關係；保留未篩選定常混態作備選。
G-R11 現已完成含新增量測耦合的有限構造；其控制尚非自主機制。
不先加入浴、丟棄結果或替換系統作用量。G-R4–G-R8 與 Route-F 的界線不變。

[推導 PDF](output/pdf/route_g_relational_readout.pdf) ·
[TeX](tex/route_g_relational_readout.tex) ·
[固定讀出卡](data/RELATIONAL_READOUT_CARD.json) ·
[全通道數值報告](output/gr10_relational_readout.md).

## G-R9b 側支：成對通道與單一出口的兩種方式（2026-10-09）

與 G-R10 平行撰寫，作為獨立側支保留。G-R12 補充密度接觸限制的適用範圍，
不修改這份側支的原始檔案或其有效的 4/9 定理。

**證明 G-R9 的額外出口是結構性的。** 把每條連線變號會讓 L 變成 4−L，所以三節點環的能譜有鏡像
spec L(π−θ)=4−spec L(θ)。任意兩個帶通量的三節點環，只要 |1,1>↔|0,2> 共振，就必然 θ_B=π−θ_A，
而且 |2,0> 也一起簡併。任何實數的節點密度接觸，對兩個出口的耦合大小都相同。

G-R9 的頂點接觸是秩一的。兩個暗態使單一出口機率對所有 γ、所有更新次數都**嚴格不超過 4/9**；
G-R9 原本只把 4/9 當弱耦合包絡。這與 G-R10 守恆的 2/3 暗態權重是同一個結構。

**到達單一出口有兩種方式。** (A) 三節點環配四節點環、接觸不變，只剩目標通道簡併；γ=0.01 時 P=0.999995。
(B) 兩個相同的環改用有方向的接觸，形成封閉的手性三角形，在 t*=2π/(3γ) 完全轉移。
兩者都要求兩個副本可以區分：能譜不同，或接觸有方向。B 仍無法把 |1,1> 製備成 G-R10 的 D+，保真度上限是 2/3。
共振通量和接觸方向仍是人為給定。586 項檢查通過（只用 numpy）。

[推導 PDF](output/pdf/route_g_paired_channels.pdf) ·
[TeX](tex/route_g_paired_channels.tex) ·
[假設卡](data/PAIRED_CHANNEL_CARD.json) ·
[驗證結果](output/gr9b_paired_channels.md).

## G-R9 event network and exchange channels (2026-10-09)

回到原文的「事件關係 → 譜 → 可比較的讀數」方向。G-R4–G-R8 的熱浴、
度規與干涉儀保留為對照，不再讓硬體校準阻塞這條主線。

**有限候選及反例檢查已完成；時間、空間與粒子質量的湧現仍未完成。**
同一三節點關聯矩陣的局部強度與 trace 固定，但改變迴路相位會改變能譜。
以兩個獨立副本的相鄰躍遷作時鐘，得到一快一慢的響應，而非普遍時間變慢。
節點數不是空間維度，無量綱譜不是實測質量，更新次序仍是明列的假設。

最重要的物理檢查：理想的選模交互作用可給接近 100% 的單通道交換；
但固定節點接觸作用會同時打開另一個**簡併出口**。交換對稱性嚴格給出
每個出口的機率不超過 1/2；弱耦合共振模型的單出口上界為 4/9。
不能把額外出口當成小修正刪掉，也不能宣稱已導出自然選模機制。

342 項新檢查通過；21 個程式的完整回歸共 5,321 項全部通過。
六頁推導已編譯並逐頁檢查。當時建議優先保留三通道接觸模型，
建立包含未讀出通道的聯合觀測與條件式時鐘，現已由 G-R10 完成；備選是先找到能排除額外通道的
獨立對稱性或物理來源。沒有 fitting，也未變更 Route-F 的門檻。

[六頁推導 PDF](output/pdf/route_g_event_network.pdf) ·
[TeX](tex/route_g_event_network.tex) ·
[固定假設卡](data/EVENT_NETWORK_CARD.json) ·
[驗證與數值結果](output/gr9_event_network.md).

## G-R8 explicit closed guided protocol — comparison model (2026-09-29)

**Effective sequence and phase bounded-done; real controls and data OPEN.**
A 1 mm symmetric guide separation, 5 ms outward ramp, 10 ms hold and
5 ms return is now specified together with the scalar guide potential,
clock preparation, splitter and final analyzer. The 1 kHz compensated
harmonic guide closes ground packets; integer-period timing also cancels
the first-order excited-mass residual. Finite-mass residuals are reported,
not mislabeled as exact all-mass closure.

The complete chosen guide cancels the ground arm phase. Both ramps
contribute to the clock phase: delta=(7.07889,6.60339)e-6 rad for E2/E3.
The total port phases are alpha_f-alpha_s and alpha_f-alpha_s-delta.
Same force and trajectory do not suffice: a different scalar guide
offset changes the common fringe by about -3.96e5 rad in this example.

Pure/dephased controls have the same path visibility. The derived
partial-transpose witness distinguishes them using joint readout;
XX, ZY and YZ need incompatible local axes, and added ZZ provides an
actually noncommuting joint control. Ideal negative witness values are
only about -1.7e-6. Even an ideal three-standard-error estimate needs
roughly 4e11 shots per witness setting, before noise or count-rate costs.
This is not an observed violation or feasible Yb+ hardware design.

If this comparison program is resumed, select/calibrate one real guide/coupler and its differential phase
noise, or reject this implementation. Do not add a time law or require
more formal precision before this physical feasibility decision.

[Derivation PDF](output/pdf/route_g_closed_path.pdf) ·
[TeX](tex/route_g_closed_path.tex) ·
[protocol card](data/CLOSED_PATH_CARD.json) ·
[verification](output/gr8_closed_path.md).
The previous G-R7 checkpoint was committed and pushed as `2aab1f1`.
G-R8 adds 80 passing checks; all 4977 checks across 20 verifiers pass.
The six-page TeX compiled in the desktop editor, and every page of the
exported PDF was visually checked. This checkpoint includes the G-R8
protocol, derivation, numerical results and synchronized roadmaps.

## G-R7 clock-path quantum kernel (2026-09-29)

**Conservative kernel bounded-done; physical interferometer remains OPEN.**
The same G-R4/G-R6 thermal gaps and proper-time action now generate
frequency, relative internal phase and ideal interference visibility.
One atom has a shared-ground three-level clock, not a tensor product
of two independent E2/E3 qubits. Separate two-level preparations are
also calculated. No new time-rate function is fitted.

For a balanced pure two-level clock, kappa=exp(-i delta/2) cos(delta/2).
It gives the internal fringe-phase contribution and |kappa| visibility.
The full scalar path/ground/guide/laser phase is not determined by the
existing differential polarizabilities and remains explicit.
The static E2/E3 weighted combination of normalized, unwrapped phases
rejects the thermal integral and recovers the proper-time difference,
subject to matched trajectories and phase/calibration controls.

**Key limitation:** an initial energy-dephased mixture can have the same
path visibility as a pure clock but no path-clock entanglement. An exact
counterexample and a joint witness are derived and matrix-checked.
Common final clock operations cannot change the unconditioned path
signal; clock Ramsey decay is not automatically a multiplicative
path-visibility decay. Actual radiation and guide noise are not fitted.

The illustrative 1 m/10 ms hold gives gravity-only phases 0.004719 rad
(E2) and 0.004402 rad (E3), but ideal visibility losses only 2.78e-6 and
2.42e-6. These are hold contributions, not a complete interferometer.
E2's tens-of-ms lifetime prevents blindly extending the unperturbed
model to its seconds-long ideal visibility zero.
Prioritize state-resolved differential phase and specified closed
paths/pulses; use joint measurements for an entanglement claim.

[Derivation PDF](output/pdf/route_g_clock_path.pdf) ·
[TeX](tex/route_g_clock_path.tex) ·
[kernel/control card](data/CLOCK_PATH_CARD.json) ·
[numerical report](output/gr7_clock_path.md).
All 66 new checks and all 4895 checks across the 19 Route-G verifiers
pass. The five-page PDF was compiled locally and visually reviewed on
every page. These are implementation checks, not empirical evidence.
G-R5/G-R6 data gaps and all Route-F gates remain unchanged.

## G-R6 equivalence-principle baseline (2026-09-29)

**Theory baseline bounded-done; empirical validation remains OPEN.**
The existing E2/E3 thermal model, polarizabilities and G-R5 outside E3
reference are preserved. Add an independently calibrated potential
contrast, with two local temperatures at each of two potential settings.
Temperature and potential are not inferred from the clock law under test.

The static metric supplies a common lapse ratio; local thermal shifts
remain transition-dependent. Their logarithms separate. Three factorial
contrasts isolate temperature, potential and a separability check.
For the illustrative 300/310 K and 1 m card, both clock channels predict
a +1.091e-16 height response, while thermal changes remain -7.337e-17
(E2) and -1.012e-17 (E3). The conventional gravity scale is NOT a measured
laboratory potential. No observations, anomaly fit or experimental bound
have been manufactured.

A separate source-backed anchor is Grotti et al.'s independently
geodetic potential magnitude 3915.88(0.30) m^2/s^2: the EEP redshift
prediction is 4.3570e-14 with 3.34e-18 propagated potential uncertainty.
Their actual clocks were Sr; this does not supply our E2/E3 thermal data
or transfer their apparatus performance.

**Useful change in the blocker:** at matched local radiation states,
even uncertain fixed BBR shifts cancel in the height contrast. The old
polarizability error therefore need not set that test's floor. Radiation
mismatch, transport-induced changes, reference and optical-link biases
still require independent control. Unknown common height-locked bias
remains exactly degenerate with a common anomalous redshift.

[Four-page derivation](output/pdf/route_g_equivalence_baseline.pdf) ·
[TeX](tex/route_g_equivalence_baseline.tex) ·
[input/acquisition card](data/EEP_BASELINE_CARD.json) ·
[numerical report](output/gr6_equivalence_baseline.md).
The 49 new checks test algebra and preservation, not experimental EEP.
At the G-R6 checkpoint all 18 verifiers passed, 4827/4827 checks in total.
The four-page PDF
was compiled locally and visually reviewed on every page.
This is not a quantum off-diagonal test, a new Ed law, or a derivation
of spacetime. The G-R5 missing records remain missing; no lab contact
or Route-F promotion is implied.

## G-R5 data audit and outside reference (2026-09-24)

Two primary data releases have now been obtained and audited. ROCIT's
2025 release includes2,324,201 E2/E3 comparator records across34 files;
the older PTB2021 release has11 published ratio points. These are real
comparison data, but they lack the paired bath states, independent
radiometry and correction ledger needed for the requested thermal test.
**The two-temperature empirical test remains open. No thermal fit was run.**

The outside reference is specified: a second independent Yb+ E3 clock,
in a separately monitored enclosure, linked to both target transitions.
Its own BBR response, drift and optical/gravity terms are modeled rather
than assumed absent. A leading-order combination of E2/E3 with weights
(-0.16004,1.16004) cancels the target's T^4 term and retains a common
target-reference change. That residual is still degenerate with unknown
common instrumental/reference bias; it is not uniquely a time effect.

The current polarizability uncertainties alone give a2.17--2.59e-18
composite error scale for300->310 K, so no sub-1e-18 claim is supported.
Independent radiometry and correction records are the next useful inputs,
not more fitting. No researcher has been contacted or apparatus built.

[Four-page derivation](output/pdf/route_g_external_reference.pdf) ·
[TeX](tex/route_g_external_reference.tex) ·
[source audit](data/clock_comparison_audit/PROVENANCE.md) ·
[reference/data contract](data/EXTERNAL_REFERENCE_CARD.json) ·
[numerical report](output/gr5_external_reference.md).
New checks46/46; full regression4776/4776. PDF compiled twice and each
page visually checked. Source audit and reference model are bounded-done;
the missing experimental records are not falsely marked complete.

## G-R4 foundation — physical source and universality (2026-09-24)

G-R4 is **bounded-done as a physical-source audit**. Select one isotropic
blackbody bath and the E2/E3 clock transitions of the same 171Yb+ ion.
The interaction -d.E and independently measured polarizabilities fix
both shift signs; no desired slowdown is fitted. Conventional spatial
radiation density is an explicit control, not an identification of Chen
Ed or G-R3's energy-per-cell candidate.

At 300 K, leading static electric-dipole shifts are -0.3604 Hz and
-0.04638 Hz, or fractions -5.235e-16 and -7.223e-17. Both go downward,
but the fractions differ by about7.25. This thermal channel is therefore
not solely a universal clock-rate rescaling. **An additional exactly
common factor is invisible in the same-bath frequency ratio** and is
not excluded. Equal fractions would be necessary, not sufficient, for
the sole-universal-factor interpretation.

The two-setpoint 300 -> 310 K ratio modulation is predicted to be
+6.325e-17 in the retained static approximation; no such new observations
are analyzed. Complete dynamic response, actual radiometry and correlated
apparatus systematics are not claimed. The numerical stress box is
conditional, not an empirical confidence statement.

Read the [five-page PDF](output/pdf/route_g_bbr_universality.pdf),
[full TeX](tex/route_g_bbr_universality.tex),
[pinned inputs](data/BBR_CLOCK_INPUTS.json),
[numerical report](output/gr4_bbr_universality.md) and [roadmap](ROADMAP.md).
Run: python3 route_g/code/verify_gr4_bbr_universality.py.
New checks91/91; complete Route-G regression4728/4728.
PDF compiled twice and visually reviewed page by page.

G-R5 above now specifies the outside reference and audits public data.
Paired raw thermal/clock records remain missing. No Route-F gate changes.

## G-R3 foundation — density and relative clocks (2026-09-24)

G-R3 is **bounded-done for one explicit candidate**. Define
Ed=epsilon_D N_D per addressed matter cell, with ground-subtracted
excitation energy; this is not an assumed spatial energy density or
the full information in a state. Couple B through V=kappa H_B Ed/E0,
while reference A is shielded. A common finite stationary constraint
gives normalized joint phase likelihoods and r_B/A=1+kappa d.
Calibration stays fixed; no slowdown function is fitted.

Two useful findings:

- The interaction sets the sign. A microscopic dispersive exchange
  model permits both faster and slower clocks, depending on detuning.
  It does not establish that higher density universally slows time.
- Unread density fluctuations produce a mixture of clock phases,
  not generally the phase at mean Ed. The exact test gives P0=5/9,
  whereas mean-density substitution gives (3+2sqrt(2))/9.

This is an environment-dependent clock-frequency shift, not yet
universal proper time. The single-cell definition does not distinguish
density from total excitation energy. Reference preparation, finite
commensurate spectra and measurement calibration remain assumptions.
The G-R2 record apparatus is not silently promoted to an energy-complete
implementation of the new stationary constraint.

Read the [density/convention card](DENSITY_CLOCK_CARD.md),
[six-page PDF](output/pdf/route_g_density_clocks.pdf),
[TeX](tex/route_g_density_clocks.tex) and
[numerical report](output/gr3_density_clocks.md).
Run: python3 route_g/code/verify_gr3_density_clocks.py.
New checks273/273; complete Route-G regression4636/4636.
The PDF is compiled twice and each page visually reviewed.
The subsequently authorized G-R4 physical-source/cross-transition audit
is recorded above; it does not silently replace this candidate's Ed.

## G-R2 foundation — saved event records (2026-09-24)

G-R2 is **bounded-done**: one initial record and one terminal readout,
with exact joint probabilities and explicit measurement backreaction.
The cyclic dial 0,1,2,0,1,2 is distinct from the stored-event count
0,1,1,2,2,2. Fixed event stamps and a one-bit epoch label distinguish
the completed episode from the initially blank one.

The exact terminal P(+) is 0 without the initial record and 2/9 with it.
Another instrument with the same initial effects gives 4/9: an event
effect alone does not specify what a record does to the system.
Pointer probabilities survive all declared links after writing.
Full-state recurrence cannot simultaneously return to blank memory
and retain a fresh record; this is not a no-go theorem for cyclic clocks.

The construction explicitly adds a finite open-history constraint,
ordered gates and an input boundary. It is NOT the unchanged G-R1
noninteracting energy constraint. Stamps are fixed by this scheduled
protocol, not measured arbitrary timestamps. No physical apparatus
energy budget, irreversible arrow, Ed interaction or clock-rate law
is claimed; the bare-energy-noncommuting terminal gate is flagged.

Read the [five-page derivation PDF](output/pdf/route_g_two_event_records.pdf),
[TeX](tex/route_g_two_event_records.tex),
[numerical report](output/gr2_two_event_records.md) and
[roadmap](ROADMAP.md).
Run: python3 route_g/code/verify_gr2_two_event_records.py.
New checks139/139; all4363 Route-G checks pass.
The PDF was compiled twice and every page visually inspected.
The subsequent G-R3 candidate and relative-clock test is now recorded
above; G-R2 itself did not define or fit a density-rate law.

## G-R1 foundation — relational quantum clock (2026-09-23)

The user has chosen **relational/emergent time**, closer to the original
document's Ei/Ed and time-event discussion. The previous G0–G2-T
KK/TOF work is retained as a comparison program, not a derivation of that
time concept and not a prerequisite for the new line.

The first bounded stage is complete. A finite Page-Wootters construction
has positive local clock/system energies and one stationary joint state.
Conditioning on the clock's event gives exact subsystem Schrödinger
evolution. Clock phase is a measurement label, not a geometric rotation
or a new spatial dimension; conversion to seconds still needs calibration.
Quantum mechanics, the subsystem split and spectra are assumed, not
derived from the original paper.

**Key finding:** identical energy statistics do not determine a relational
history. In the explicit three-level pair, coherent and energy-dephased
states have the same local marginals and joint energies, but
P(+|phi)=(1+2cos(phi))²/9 versus1/3. Ordinary energy density alone therefore
cannot be the entire time-defining information. This does not establish
or universally refute the source's still-undefined Ed law.

G-R1 also fixes the finite-clock/POVM normalization and constraint-invariant
observables. It does not yet construct sequential measurements, accumulated
event records, an arrow of time, emergent space, mass or gravity.
No new detector calculation or freely chosen slowdown law is introduced.

The subsequent **G-R2** record task is now completed above within an
explicit finite protocol extension. G-R3 above is a separate density model.

Read [the interpretation card](RELATIONAL_TIME_CARD.md),
[derivation PDF](output/pdf/route_g_relational_clock.pdf),
[TeX](tex/route_g_relational_clock.tex) and
[numerical report](output/gr1_relational_clock.md).
Run: python3 route_g/code/verify_gr1_relational_clock.py.
New algebra checks109/109 pass; all4115 comparison checks also pass,
total4224/4224. The five-page PDF was compiled twice and each page
visually checked using the PDF workflow, with no final layout/reference
warnings. No empirical validation is claimed.

## Preserved comparison results

The sections below record the previous program. Their conditional
conclusions remain valid, but their next-step suggestions are scoped
to that program and do not override the relational-time priority.

## G2-T — Separate mass metrology from signed-mode readout (2026-09-23)

Bounded-done: the mathematical measurement audit is complete; a physical
instrument is not. The action, earlier source budget and response remain
unchanged. No new Gaussian scan or sign-sensitive coupling was activated.

- **Different masses:** TOF plus independently constrained momentum gives
  m²=p²[(cT/L)²−1]. The full (p,T,L) covariance, source start time and
  exact finite-error boxes are derived. Neutral X has no ordinary
  magnetic-curvature momentum readout; the formula alone does not
  supply the missing measurement.
- **A same-action alternative:** TOF plus recoil energy AND direction
  algebraically determines mass for a known target at rest. The existing
  S2-only response supplies neither the recoil vector nor tagged X TOF.
  At one illustrative 10 keV xenon recoil, an angular-only 1% mass budget
  would require about0.896 arcsec, with all other inputs exact.
  This is a severe conditioning requirement, not achieved hardware.
- **Same mass, opposite signs:** retain G2-R's conditional Phi-source
  correlation, not an assumed preparation. A purely sign-odd amplitude
  is still rate-blind: an even/odd interference term in the same channel,
  or another calibrated signed response, is needed. The direct Higgs
  source remains at50% optimal sign error.

The at-rest illustration Lambda=5 GeV, E=62.54 GeV, L=10 m gives
139.214 ps separation between j=0 and abs(j)=1, not between +1 and −1.
This is not a real LHC beam or a timing calibration.
Any additional gate can only reduce the previous3.96e-6 count ceiling.
Do not optimize the rejected on-shell-Higgs/xenon chain.

Next, require an actual source timestamp and momentum/energy measurement
mechanism before an instrument forecast. If signs matter, prioritize a
physically tagged Phi-source correlation; a new interaction is a separate
explicit proposal. Production observables without rare rescattering
remain the better lead for the rejected source.

Artifacts: [measurement input card](data/TOF_READOUT_CARD.md),
[numerical report](output/g2_tof_mode_audit.md),
[TeX](tex/route_g_tof_mode_audit.tex),
[PDF](output/pdf/route_g_tof_mode_audit.pdf).
New checks97/97; complete Route-G regression4115/4115.
The five-page PDF was compiled twice and every page visually checked
under the PDF workflow, with no final layout or reference warnings.

## G2-H — Actual accelerator source budget: reject this rescattering chain (2026-09-23)

Bounded-done. Use ordinary on-shell LHC Higgs production as a **separate,
drive-off source** for the same X-only portal, not the original prepared
Phi-X mode-conversion collision. One published Run-2 interaction-point
dataset has 139 fb^-1; the SM production input55.6 pb gives7.7284 million
Higgs bosons. Under the retained invisible allowance, at most1.6539 million
X plus anti-X can be produced. This is an integrated source budget,
not a measured dark flux or a built LHC-to-XENON beam.

The same coupling determines production AND nuclear scattering. Even
assigning every particle the maximum xenon chord, arbitrary favorable
Higgs boosts, and efficiency one, a continuous bound over Lambda=1–30 GeV
gives **fewer than3.96e-6 events** in the retained elastic NR window.
A generous input stress gives5.35e-6. Actual geometry, attenuation,
detector live time and response losses cannot improve that single-pass,
nonmultiplying bound. No detailed beam Monte Carlo is justified here.
The high-scale part of the earlier map is not a rescue: on-shell Higgs
production itself closes at Lambda=12.508 GeV (12.2651 for abs(j)=1).

The source also changes the mode-inference question. Direct scalar Higgs
decay makes j=+1 and -1 equally likely with identical full four-dimensional
momentum distributions. The diagonal probe is sign-blind. **Timing,
direction and independent momentum readout all remain at50% optimal
sign error for this source**, not the old asymmetric source's14.057%.
Different abs(j) masses and opposite signs of one degenerate mass must
not be conflated. No statement of all-orders full-theory symmetry is made.

Reject this source/readout realization, not Route G as a whole. Next
consider production/missing-momentum inference without a second tiny
scattering probability; if signed conversion is essential, first require
a genuinely sign-sensitive preparation/coupling. Off-shell production,
other response channels and new interactions are not calculated or
silently ruled out. No additional Gaussian scan or GeV pump was added.

Artifacts: [source card](data/HIGGS_SOURCE_CARD.md),
[numerical report](output/g2_higgs_source.md),
[TeX](tex/route_g_higgs_source.tex),
[PDF](output/pdf/route_g_higgs_source.pdf).
New checks389/389; complete Route-G regression4018/4018.

## G2-X — Real xenon response and conditional physical feasibility (2026-09-23)

The selected conditional branch is an X-only, KK-diagonal Higgs portal,
Lambda=1–30 GeV, and natural liquid xenon. The range crosses the measured
Higgs mass's pair threshold Lambda=mh/10=12.508 GeV; it does not determine
the radius or identify a known particle with X. The old collision kernels
remain unchanged after an explicitly declared tree mass matching.

We use the official **XENON1T S2-only 2019 analysis/2020 response release**,
not a fabricated efficiency or the latest halo-WIMP exclusion curve.
The pinned NR/S2 matrices include all selection losses; the exposure is
356770 kg day. True NR energies are limited to0.7–50 keV, and complete
observed bins to150.027–3000 PE. We do not extrapolate response outside
that interval or multiply a second fiducial efficiency.

The map combines the conditional ATLAS B_inv<.107 bound on the full
open complex X tower, the retained-action vacuum condition, and the
required at-detector flux for **three expected accepted recoils**.
That count target is not a discovery significance or a confidence limit.
No physical incoming flux has been supplied, so no actual detectable
region or xenon coupling exclusion is invented.

**New physical finding:** below every recoil endpoint, the scalar kernel
factorizes as d_sigma/d_ER=(lambda_X²/p_X²) H(ER). Folding the real
energy-only S2 response preserves identical normalized shapes for the
two recoil signs. It changes their event priors but supplies no sign
information in this retained window. Accepted priors are 85.943%/14.057%,
and the best S2-only error is **14.057%**, merely a majority guess.
The old2.20% direct-momentum error
cannot be transferred to this readout by improving an S2 resolution.

The response-weighted cross section is 7.99989e-39 cm² times
lambda_X²/(Lambda/GeV)². At Lambda=1, 5, 30 GeV the conditional maximum
couplings require respectively 5.07e9, 2.15e10, 4.32e6 cm⁻²s⁻¹ incident
flux for three accepted events. These are requirements, not achievable
beams. The fN-only flux variation is about −11%/+13%, not a total error.
The minimum recoil endpoint is 9.543 MeV, proving the entire 0.7–50 keV
component is below every endpoint across the continuous scale range.

There is also no realized source: the retained drive now corresponds to
Omega=.2–6 GeV, approximately4.84e22–1.45e24 Hz. Its prescribed reservoir
is not a specified laboratory oscillator. If the goal is event counting,
next supply production/transport and actual at-target flux; if the goal
is sign identification, change the observable to independently measured
momentum/timing, direction or a reachable recoil endpoint.

Artifacts: [feasibility figure](output/figures/g2_xenon_feasibility.png),
[numerical report](output/g2_xenon_feasibility.md),
[TeX](tex/route_g_xenon_feasibility.tex),
[PDF](output/pdf/route_g_xenon_feasibility.pdf), and
[data provenance](data/xenon1t_s2only/PROVENANCE.md).
The new verifier passes 573/573 checks; the complete Route-G regression
passes **3629/3629**. This milestone is bounded-done as a conditional
physical feasibility test, not a validated particle or detector design.

## G2-P — Physical scale and visible-probe audit (2026-09-23)

The dimensionless readout forecast does not determine an energy unit.
With Lambda=1/R, all energies and resolutions co-scale, K scales as
Lambda^-2, and the conditional error stays 2.20225%. Synthetic rescalings
(.1,1,10) pass 877/877 checks; these are not proposed GeV scales.
Three calibrated, consecutive **signed** mode masses determine the
quadratic spectrum. A fourth must satisfy the out-of-fit test
`m_2² - 3 m_1² + 3 m_0² - m_-1² = 0` at declared tree accuracy.
A universal mass² shift cannot repair wrong mode spacings.

We derive, but do not activate, a candidate circle-uniform Higgs-density
coupling to the neutral scalar towers. It is a four-dimensional EFT,
not a completed five-dimensional SM embedding or a Route-F portal.
It preserves KK labels but shifts the common masses. Coupling BOTH
towers also adds Higgs-mediated elastic Phi-X scattering, changing the
old inclusive fractions. A detector-facing X-only coupling is the
minimal matching-scale option, not an all-orders protected zero for Phi.

This produces a real physical tradeoff: the same coupling governs
nucleon scattering and the summed open-tower Higgs decay width.
Keeping the old X mass with no added X self-quartic also requires
`lambda_X <= 50 Lambda²/v²` to avoid a negative underlying X mass and
runaway. Increasing a nominal probe strength is therefore not a free
way to make the toy recoil partner measurable.

No actual energy anchor, sensor calibration or target has been supplied.
A single recoil-energy deposit is not a momentum measurement; the
scattering-angle and target response must be included. See the
[physical input card](PHYSICAL_INPUT_CARD.md),
[derivation](tex/route_g_physical_anchor.tex),
[PDF](output/pdf/route_g_physical_anchor.pdf),
[scale tests](output/g2_scale_anchor.md) and
[probe-normalization tests](output/g2_probe_coupling.md).
Next choose a physical sector/scale for a coupling-versus-constraint
feasibility test, or supply real apparatus response data. This bounded
audit is not hardware realization, a mass fit, or further Gaussian tuning.
The scale and candidate-probe verifiers pass 877/877 and 113/113 checks;
all 2066 existing checks also pass. The four-page PDF was visually reviewed.

## G2-M — Selected readout contract (2026-09-23)

Choose momentum-only readout, keeping the drive on, sigma_i=.1 and
nominal sigma_d=.05. Freeze the rule: predict j=+1 for reconstructed
x<1.25892910, otherwise j=-1. Nominal overall error is 2.20225%.
The class-conditional errors are 1.0315% and 6.2279%: overall <=5%
does NOT imply at least 95% recall for each sign.

For true x=(1+a)p_f+b+Gaussian(0,sigma^2), stress
|a|<=.01, |b|<=.02 and .04<=sigma<=.06 without retraining.
The 27-point sampled maximum is 3.8648%; an eight-cell continuous-box
CDF envelope is about 4.46%. Its inequality covers the nuisance box
with convergence-tested integration, not interval-certified arithmetic.
The frozen-rule verifier passes 154/154 checks.

The noisy-tag alternative passes 125/125 checks. At sigma_d=.1 the
declared symmetric ternary T_eta=(1-eta)I+eta U needs eta about .1765
or less. This is NOT a generic "88% tag accuracy" requirement:
always reporting q=0 is 88.98% accurate here but adds zero information,
leaving recoil-sign error at 5.94485%. The full confusion matrix matters.

This closes the engineering readout calculation, not hardware design.
X is a recoil field, not a completed instrument. The physical energy
scale, sensor coupling, mass-label response and acceptance are missing.
Next choose a physical realization or provide calibration data,
not indefinitely finer Gaussian scans.

## G2-S/D — Resolution and an activated powered background (2026-09-23)

The user has now activated the time-dependent option. The undriven
G2/G2-R results remain intact as the reference; the separate driven
branch explicitly changes the quartic to g(t)=g[1+epsilon cos(Omega t)].
The engineering pump card is epsilon=.5, Omega=.2. It exchanges energy
q Omega, not compact momentum, and leaves the free mass tower unchanged.
This is a prescribed external reservoir, not a derived closed-system pump.

G2-S adds an incoherent, p>=0 truncated-normal incoming distribution
around p0=.2 and a Gaussian reconstructed-momentum readout. All rates
are integrated before normalizing the selected m=0, |j|=1 sample.
The 50-card scan uses a declared 5% optimal sign-error criterion,
not an experimental confidence level or an assumed instrument.

| Parent beam width sigma_i | Readout width sigma_d | No drive | Drive, q unknown | Drive, ideal q tag |
|---:|---:|---:|---:|---:|
| .1 | .1 | 3.77384% | 5.94485% | 3.77589% |
| .2 | .1 | 4.84993% | 6.83823% | 4.85210% |
| .4 | .1 | 11.0294% | 12.2710% | 11.0331% |

The drive creates six selected recoil lines. Two opposite-sign
components lie at 1.20257369 and 1.18924247, only .01333122 apart.
Thus adding power does not automatically improve identifiability.
These lines are distinct at zero noise; finite-resolution inference
uses their full weights, not a smallest-gap rule alone.
An ideal q tag is an information benchmark, not a constructed detector.
At sigma_i=.1, reducing sigma_d to .05 gives 2.20225% driven untagged error.

The sharp-beam driven ledger retains all 66 open (l,m,q) channels.
Total K=2.10563491e-6 and mean matter-absorbed work per scattering is
.00900097215; without luminosity neither is an absolute probability
or a pump power. G2-S passes 272/272 checks and G2-D passes 565/565.
These certify the implementation within its tree/long-time assumptions.
No four-dimensional collision packet, finite-pulse prediction or
experimental mass fit has been supplied.

## G2-R — Joint output and recoil (2026-09-23)

Bounded-done at tree level: 357/357 reproducible checks pass, including
regression against the unchanged G2 rates. The four-page derivation PDF
has been compiled and visually reviewed.

The same action, parameter card and detector preparation now give a
joint conditional event distribution for the output Phi mode m and
detector recoil j. No interaction or fitted parameter is added:

\[
P(m,j\mid{\rm scattering})
=\frac{w_{m+j-n}K_{m+j-n,m}}{\sum_{l,m'}w_lK_{lm'}}.
\]

The report separates all scattering events (including elastic collisions)
from mode-changing events. It includes full joint matrices, marginals,
conditional distributions, recoil momenta/energies and the ideal
isotropic two-body angular law. It is not a probability of an arbitrary
incoming packet having an encounter.

The physically important distinction is the readout: a detector mass
measurement gives |j|, not the sign of j. On the alpha=.25 card, adding
outgoing COM momentum distinguishes the two signs in nonelastic
channels, provided the incoming momentum and model parameters are known.
For m=0, |j|=1, the two predicted momentum lines are 1.02175458 and
1.36191317. Elastic events retain the sign ambiguity.

This is model-dependent kinematic reconstruction, not an independent
measurement of compact momentum or an entanglement/localization witness.
Finite beam width, detector resolution and efficiencies are not assigned
fictitious values. A calibrated readout can be applied next; absolute
encounter probabilities still require four-dimensional packets.

## G2 — Local dynamical conversion (2026-09-23)

G2 adds one neutral complex detector field X and the positive local
potential kappa5 |Phi|² |X|². The detector is localized by a quantum
wavepacket, not a pinned external defect. Its recoil makes the process

\[
\phi_n+X_l\longrightarrow\phi_m+X_{l+n-m}
\]

possible, with one tree amplitude M=-g, g=kappa5/(2 pi R).
Total four-dimensional energy/momentum, compact momentum and both
charges are conserved. The outgoing excitation occupies another existing
mass branch; no coordinate transformation changes a mass eigenvalue.
This action is an explicit minimal candidate, not uniquely derived from
the motivating paper.

On the unchanged G1 quarter-holonomy card (R=1, M5=0.5, alpha=0.25),
add MD=5, g=0.05 and incoming COM momentum 0.2. The component
Phi_1 + X_0 -> Phi_0 + X_1 has outgoing momentum 1.02175458 and
tree cross section 6.27164081e-6 in inverse-square common energy units.
The Phi rest-energy decrease 0.78727421 pays for detector internal
recoil 0.09901951; the remaining 0.68825469 becomes ordinary kinetic
energy. No external power source is present.

The finite detector preparation is localized around theta=0.7 with
coefficients c_l proportional to exp[-l²/(4*1.2²)] exp[-i l theta0],
l=-4,...,4. Different components have different collision energies.
Tracing over recoil removes cross terms for a fixed incoming/outgoing
Phi mode. A common-overlap averaged sigma*v is a rate coefficient,
not an absolute encounter probability; the latter still needs specified
four-dimensional envelopes and geometry.

The result is **tree-level EFT only**. The classical vacuum is stable
and the G1 quadratic tower is unchanged, but interacting loop masses,
counterterms and higher operators have not been calculated. G1's exact
free response is not promoted to an all-orders interacting identity.
No measured particle data were fitted.
The G2 verifier passes **262/262 implementation checks**; the G1
regression still passes 331/331. The tree conversion milestone is
complete within this scope, not a closure of the full physical theory.

## First bounded milestone: G1

The initial prototype is a positive-energy complex scalar on fixed
four-dimensional Minkowski spacetime times one circle. One shared
compactification radius R, bulk mass M5 and background holonomy alpha
determine the entire tower:

\[
m_n^2=M_5^2+(n+\alpha)^2/R^2,\qquad n\in\mathbb Z.
\]

Two probes at opposite points of the same circle have fixed interactions,
including the parallel transporter between them. They see the SAME poles
with different residues. Their normalized relative weights are

\[
p_{\pm,n}=\frac{1\pm\cos[\pi(n+\alpha)]}{2},\qquad
p_{+,n}+p_{-,n}=1.
\]

These are probe weights, not decay probabilities. At a degenerate mass,
residues are summed over the complete eigenspace.
In particular, at alpha=0 a degenerate sine standing wave can be dark
to BOTH probes: the nonzero branch sum does not ensure visibility of
every superposition. The mass pole remains visible through the other
combination.

**The useful distinction:** changing a basis leaves masses and the
correctly transformed response invariant; changing a physical holonomy
or radius changes the tower. A mode dark to one probe still exists.
No measured particle masses are used to select the example parameters.

## Files and reproduction

- [Research plan and rejection gates](ROADMAP.md)
- [G2-X feasibility calculation](output/g2_xenon_feasibility.md), [code](code/verify_g2_xenon_feasibility.py), [figure](output/figures/g2_xenon_feasibility.png), [TeX](tex/route_g_xenon_feasibility.tex) and [PDF](output/pdf/route_g_xenon_feasibility.pdf)
- [G2-P physical input card](PHYSICAL_INPUT_CARD.md), [TeX](tex/route_g_physical_anchor.tex) and [PDF](output/pdf/route_g_physical_anchor.pdf)
- [Scale-anchor report](output/g2_scale_anchor.md) and [code](code/verify_g2_scale_anchor.py)
- [Candidate probe report](output/g2_probe_coupling.md) and [code](code/verify_g2_probe_coupling.py)
- [G2-M frozen rule and calibration report](output/g2_readout_contract.md), [code](code/verify_g2_readout_contract.py) and [data](output/g2_readout_contract.json)
- [Noisy-tag comparison](output/g2_noisy_tag.md), [code](code/verify_g2_noisy_tag.py) and [data](output/g2_noisy_tag.json)
- [Readout-contract derivation](tex/route_g_readout_contract.tex) and [PDF](output/pdf/route_g_readout_contract.pdf)
- [G2-S finite-resolution report](output/g2_resolution.md), [code](code/verify_g2_resolution.py) and [data](output/g2_resolution.json)
- [G2-D powered-channel report](output/g2_driven.md), [code](code/verify_g2_driven.py) and [data](output/g2_driven.json)
- [G2-S/D derivation](tex/route_g_resolution_drive.tex) and [PDF](output/pdf/route_g_resolution_drive.pdf)
- [G2-R joint prediction report](output/g2_recoil_joint.md)
- [G2-R derivation](tex/route_g_recoil_joint.tex) and [PDF](output/pdf/route_g_recoil_joint.pdf)
- [G2-R executable](code/verify_g2_recoil_joint.py) and [full joint data](output/g2_recoil_joint.json)
- [G2 local action, recoil and packet derivation](tex/route_g_local_conversion.tex)
- [G2 typeset derivation](output/pdf/route_g_local_conversion.pdf)
- [G2 numerical report](output/g2_local_conversion.md)
- [G2 executable](code/verify_g2_local_conversion.py) and [saved tests](output/g2_local_conversion.json)
- [Action and full short derivation](tex/route_g_scheme_a.tex)
- [Typeset derivation](output/pdf/route_g_scheme_a.pdf)
- [Reproducible numerical checks](code/verify_g1_circle_spectrum.py)
- [Numerical report](output/g1_circle_spectrum.md)
- [Saved spectra, residues, tests and source hash](output/g1_circle_spectrum.json)
- [Sources and interpretation boundary](SOURCES.md)

~~~sh
python3 route_g/code/verify_g1_circle_spectrum.py
python3 route_g/code/verify_g2_local_conversion.py
python3 route_g/code/verify_g2_recoil_joint.py
python3 route_g/code/verify_g2_resolution.py
python3 route_g/code/verify_g2_driven.py
python3 route_g/code/verify_g2_readout_contract.py
python3 route_g/code/verify_g2_noisy_tag.py
python3 route_g/code/verify_g2_scale_anchor.py
python3 route_g/code/verify_g2_probe_coupling.py
python3 route_g/code/verify_g2_xenon_feasibility.py
python3 route_g/code/verify_g2_higgs_source.py
python3 route_g/code/plot_g2_xenon_feasibility.py
~~~

G1 uses NumPy; G2 uses NumPy and SciPy; the G2-X figure uses Matplotlib.
From the repository root, after generating the figure, build its note:

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=route_g/output/pdf route_g/tex/route_g_xenon_feasibility.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=route_g/output/pdf route_g/tex/route_g_xenon_feasibility.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=route_g/output/pdf route_g/tex/route_g_higgs_source.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=route_g/output/pdf route_g/tex/route_g_higgs_source.tex
~~~

The four engineering cards are R=1, M5=0.5 with alpha=0, 0.25, 0.5,
and R=2, M5=0.5, alpha=0.25, in common arbitrary energy units.
One spectral computation is checked independently against a link-covariant
finite-difference operator and explicit gauge/basis transformations.
This is not a new AP-E soliton lattice scan.
The independently rerun verifier passes **331/331 implementation checks**.
Halving the grid spacing gives low-spectrum error ratios 3.98--3.99,
consistent with the derived second-order convergence; the truncated
responses satisfy their analytic tail bounds. These are code checks,
not experimental evidence for an extra dimension.

## What is and is not being claimed

| Claim | Status |
|---|---|
| One action produces a correlated tower and probe couplings | Analytically derived; numerical verification in G1. |
| Coordinates alone change the particle masses | Rejected by basis covariance. |
| Darkness in one channel means the mode ceases to exist | Rejected for the two-probe prototype. |
| A physical change of alpha or R can change the spectrum | Demonstrated between the prescribed static cards; symmetries can still relate equal spectra. |
| Every state must be visible in at least one of these two probes | False in a degenerate eigenspace: a joint dark standing wave exists at alpha=0. |
| The background dynamically selects alpha and R | Not yet modeled. |
| A collision physically changes the occupied Phi mode | G2 gives an allowed tree-level process with dynamical detector recoil. G1 alone does not. |
| A complete finite-encounter probability has been numerically computed | Not claimed: cross sections and a scoped common-overlap rate are supplied. |
| An actual nuclear-recoil response has been folded | G2-X uses the pinned XENON1T release; source flux and a new signal likelihood are still missing. |
| S2-only readout realizes the old momentum sign classifier | Rejected in the retained scalar-current model/window: normalized shapes coincide; best error is 14.057%. |
| A Run-2 on-shell Higgs source supplies useful xenon rescattering counts | Rejected for the retained elastic single-pass channel: even perfect interception gives fewer than3.96e-6 events. |
| Timing or momentum resolves the direct Higgs source's opposite signs | Rejected at the declared tree level: full four-dimensional likelihoods coincide; best sign error is50%. |
| Electron, muon, quarks or three families are identified with this tower | Not claimed; the present field is scalar, not a chiral fermion. |
| The original paper's Ei/Ep/En have been derived as these fields | Not claimed. |
| Negative energy, emergent time, superluminal travel, black holes or galaxy curves are explained | Not included. |
| This is a complete superstring compactification or a Spin(10) embedding | Not claimed. |

R here is a physical circle radius, not an identification with the symbol
R or the dimensionality discussion in the source paper. Alpha is a
modeling hypothesis motivated by internal phases, not a measured Ei phase.
The ordinary background spacetime is assumed in G1, not derived as emergent.

## Connection to Route F

The previous Route-F low-order flavor/seesaw tension remains unchanged.
Only a later explicit map from shared geometry and normalized modes to
the P54 fields, couplings and thresholds could connect the two programs.
That map would be a new tested hypothesis, not an inference from similar
pictures. No full matching or physical fit is promoted by G1.

G2 implements the dynamical-detector option. Its heavy finite recoil
bypasses the previously closed one-body emission process by supplying
an incoming collision partner, not by violating the old inequality.
G2-R calculates recoil-resolved predictions and mass-only coarse
graining. G2-S/D adds finite-resolution forecasts and a powered branch.
G2-M selects the momentum-only frozen readout and quantifies calibration
margin; noisy sideband tagging remains a conditional alternative.
G2-P adds the scale-identifiability proof and a conditional visible-sector
coupling audit. No energy scale or measured response is fabricated.
G2-X now makes a conditional Higgs/xenon choice, folds a real public
response and computes the required flux under the declared constraints.
G2-H now tests an actual LHC production budget and rejects its xenon
rescattering realization with a boost-independent upper bound.
Next examine production-only/missing-momentum observables, or require
a physical sign-sensitive preparation if signed conversion is essential.
Specified finite-encounter
packets and a pump envelope are needed for absolute probabilities or
finite-pulse interference, not to reopen the completed conditional
rate calculation. Route F remains independent.
