# ガソリンスタンド（SS）の参入データを Berry (1992) のモデルから作るスクリプト（第2版）
# - 市区町村の人口・面積・人口密度・課税所得・都道府県は、教科書の病院データに含まれる実在の 1,459 市区町村の値
# - SSの候補地とその属性、どの候補地が営業しているか（Entry）はモデルから作る
# - 単位と式は R の推定コード（main_gas_Berry1992.R）とまったく同じ
import numpy as np, pandas as pd
from math import erf, sqrt

h = pd.read_csv("../data_hospital_Berry1992.csv", encoding="utf-8-sig")
m = (h.groupby("CityCode")
       .agg(Prefecture=("Prefecture","first"), Population=("Population","first"),
            Menseki=("Menseki","first"), PopDensity=("PopDensity","first"),
            TaxableIncome=("TaxableIncome","first"))
       .dropna().reset_index())
M = len(m); K = 8
rng = np.random.default_rng(1992)

# 候補地の数（人口と面積が大きいほど多い。最大8）
m["NumCandidates"] = np.clip(np.round(1 + m.Population/5000 + m.Menseki/60), 2, K).astype(int)
valid = np.arange(K)[None] < m.NumCandidates.values[:,None]

# 候補地の属性（都市部ほどセルフ式・地方ほど洗車整備が多い）
expit = lambda x: 1/(1+np.exp(-x))
ld = np.log(m.PopDensity.values/1000)[:,None]*np.ones((1,K))
Z = np.zeros((M,K,5))
Z[:,:,0] = rng.binomial(1, expit(-0.3 + 0.6*ld))                   # Self    セルフ式
Z[:,:,1] = rng.binomial(1, 0.7, (M,K))                              # Major   大手元売の系列
Z[:,:,2] = rng.binomial(1, np.where(Z[:,:,0]==1, 0.4, 0.15))        # Open24h 24時間営業
Z[:,:,3] = rng.binomial(1, expit(0.0 - 0.5*ld))                    # Service 洗車・整備
Z[:,:,4] = rng.binomial(1, 0.5, (M,K))                              # Roadside 幹線道路沿い

# 市場の変数（R と同じ単位）
X = np.column_stack([np.ones(M), np.log(m.Population/1e6), np.log(m.Menseki/100), np.log(m.TaxableIncome/1000)])

# ---- 本当のパラメータ（教科書と同じ形: 可変利潤 > 固定費用 なら営業） ----
# 可変利潤 = beta0 + beta1*LogPop + beta2*LogMenseki + beta3*LogIncome - delta*log(N) + rho*u_m
# 固定費用 = alpha1*Self + alpha2*Major + alpha3*Open24h + alpha4*Service + alpha5*Roadside - sqrt(1-rho^2)*u_i
alpha = np.array([-0.6, -0.5, -0.3, -0.4, -0.5])    # マイナス = 固定費用が低い（利潤が高い）
beta_slope = np.array([1.0, 0.4, 0.3])
delta, rho = 1.6, 0.5
u_m = rng.standard_normal(M); u_i = rng.standard_normal((M,K))
logk = np.log(np.arange(1,K+1))

def n_star(b0, extra=0.0):
    var = (X[:,1:]@beta_slope + b0 + rho*u_m + extra)[:,None] - delta*logk     # M x (N の候補)
    fc  = np.where(valid, Z@alpha - np.sqrt(1-rho**2)*u_i, np.inf)              # M x 候補地
    nsim = (var[:,:,None] > fc[:,None,:]).sum(-1)                               # N 軒いるとして黒字の候補地数
    return np.where(nsim >= np.arange(1,K+1), np.arange(1,K+1), 0).max(-1)      # 均衡のSS数

# 定数 beta0 は「SS過疎地（3か所以下）の割合」が実際の値 21.7%（372/1,718 市町村）になるよう調整
lo, hi = -10.0, 10.0
for _ in range(40):
    c = (lo+hi)/2
    if (n_star(c) <= 3).mean() > 0.217: lo = c
    else: hi = c
beta0 = round((lo+hi)/2, 3)
N = n_star(beta0)

# どの候補地が営業するか: 固定費用の低い（利潤の高い）候補から N 軒（Berry の仮定）
fc = np.where(valid, Z@alpha - np.sqrt(1-rho**2)*u_i, np.inf)
rank = fc.argsort(1).argsort(1)
Entry = (rank < N[:,None]) & valid

rows = []
sid = 1
for i in range(M):
    for k in range(m.NumCandidates[i]):
        rows.append(dict(StationID=sid, CityCode=m.CityCode[i], Prefecture=m.Prefecture[i],
                         Population=m.Population[i], Menseki=m.Menseki[i], PopDensity=m.PopDensity[i],
                         TaxableIncome=m.TaxableIncome[i], NumCandidates=m.NumCandidates[i],
                         Self=int(Z[i,k,0]), Major=int(Z[i,k,1]), Open24h=int(Z[i,k,2]),
                         Service=int(Z[i,k,3]), Roadside=int(Z[i,k,4]), Entry=int(Entry[i,k])))
        sid += 1
pd.DataFrame(rows).to_csv("data_gas_station_sim.csv", index=False, encoding="utf-8-sig")

# 政策（答え合わせ用）: SS過疎地（今3か所以下）の市町村で固定費用を30%補助
# 利潤が人口に比例する設定なので、log(人口)の係数 beta1 を使って beta1*(-log(0.7)) を可変利潤に足すのと同じ
small = (m.Population < 50000).values
kaso = (N <= 3)
sub = beta_slope[0]*(-np.log(0.7))
N_cf = n_star(beta0, extra=np.where(kaso, sub, 0.0))

with open("sim_true_parameters.txt", "w", encoding="utf-8") as f:
    f.write("ガソリンスタンド疑似データの「本当の」設定（第2版。Rの推定コードと同じ形・同じ単位）\n\n")
    f.write("可変利潤 = beta0 + beta1*LogPop + beta2*LogMenseki + beta3*LogIncome - delta*log(N) + rho*u_m\n")
    f.write("固定費用 = alpha1*Self + alpha2*Major + alpha3*Open24h + alpha4*Service + alpha5*Roadside - sqrt(1-rho^2)*u_i\n")
    f.write("可変利潤 > 固定費用 なら営業。LogPop=log(人口/100万), LogMenseki=log(面積/100km2), LogIncome=log(課税所得/1000)\n\n")
    names = ["Self","Major","Open24h","Service","Roadside"]
    for n_, a in zip(names, alpha): f.write(f"alpha_{n_} = {a}\n")
    f.write(f"beta0 (定数) = {beta0}\nbeta_LogPop = 1.0\nbeta_LogMenseki = 0.4\nbeta_LogIncome = 0.3\n")
    f.write(f"delta = {delta}\nrho = {rho}\n\n")
    f.write("読み方: delta が beta_LogPop (=1.0) と同じなら客を分け合うだけ。それを超える分が値下げ競争の効果。\n\n")
    f.write(f"全体: {M} 市区町村, 候補地 {int(valid.sum())}, 営業SS {int(Entry.sum())}\n")
    f.write(f"  SS数の分布(0〜8か所): {np.bincount(N, minlength=K+1).tolist()}\n")
    f.write(f"  SS過疎地(3か所以下): {kaso.sum()} 市区町村 ({kaso.mean():.1%})\n\n")
    f.write(f"推定に使う人口5万人未満: {small.sum()} 市町村\n")
    f.write(f"  SS数の分布(0〜8か所): {np.bincount(N[small], minlength=K+1).tolist()}\n")
    f.write(f"  SS過疎地: {(kaso&small).sum()} 市町村\n\n")
    f.write("【答え合わせ用】人口5万人未満のSS過疎地で固定費用の30%を補助（実現した誤差のもとで計算）\n")
    f.write(f"  SS過疎地: {(kaso&small).sum()} → {((N_cf<=3)&small).sum()} 市町村\n")
    f.write(f"  対象市町村のSS合計: {N[kaso&small].sum()} → {N_cf[kaso&small].sum()} か所\n")
print(open("sim_true_parameters.txt", encoding="utf-8").read())
