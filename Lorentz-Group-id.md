# Grup Lorentz

**Grup Lorentz** merupakan grup simetri fundamental dalam relativitas khusus, yang terdiri atas semua transformasi koordinat linear pada ruangwaktu Minkowski datar yang mempertahankan invariansi interval ruangwaktu (dan oleh karena itu mempertahankan kelajuan cahaya $c$ serta struktur kausal ruangwaktu).

------------------------------------------------------------------------

## 1. Definisi dan Invariansi Metrik

Tinjau ruangwaktu Minkowski 4-dimensi $\mathbb{R}^{1,3}$ yang diparameterisasi oleh koordinat lokal datar kontravarian $x^a = (ct, x, y, z)^T$ ($a, b, c, d \in \{0, 1, 2, 3\}$), dan dilengkapi dengan tensor metrik Minkowski (menggunakan konvensi tanda $(+,-,-,-)$):

$$\eta_{ab} = \begin{pmatrix} 1 & 0 & 0 & 0 \\ 0 & -1 & 0 & 0 \\ 0 & 0 & -1 & 0 \\ 0 & 0 & 0 & -1 \end{pmatrix}$$

*(Catatan konvensi indeks: dalam dokumen ini, indeks Latin $a, b, c, d, \dots \in \{0,1,2,3\}$ digunakan untuk merepresentasikan komponen pada koordinat lokal ruangwaktu datar atau kerangka ortonormal tetrad, sedangkan indeks Yunani $\mu, \nu, \dots$ dicadangkan untuk koordinat umum pada ruangwaktu melengkung.)*

Kuadrat interval ruangwaktu invarian antara dua kejadian yang terpisah oleh $dx^a$ adalah:

$$ds^2 = \eta_{ab} dx^a dx^b = c^2 dt^2 - dx^2 - dy^2 - dz^2$$

Suatu transformasi linear $x'^a = \Lambda^a{}_b x^b$ mempertahankan $ds^2$ tetap invarian jika dan hanya jika matriks riil $4 \times 4$ $\Lambda$ memenuhi:

$$\eta_{cd} \Lambda^c{}_a \Lambda^d{}_b = \eta_{ab} \quad \Longleftrightarrow \quad \Lambda^T \eta \Lambda = \eta$$

Himpunan semua matriks riil $4 \times 4$ yang memenuhi syarat ini membentuk **grup Lorentz penuh** (*full Lorentz group*), yang dinotasikan sebagai $O(1,3)$. Grup ini merupakan grup Lie non-kompak berdimensi-6.

------------------------------------------------------------------------

## 2. Struktur Topologis: Empat Komponen Terhubung

Dengan mengambil determinan dari $\Lambda^T \eta \Lambda = \eta$, diperoleh $(\det \Lambda)^2 = 1$, sehingga $\det \Lambda = \pm 1$. Peninjauan terhadap komponen $(0,0)$ dari relasi pendefinisian tersebut memberikan:

$$(\Lambda^0{}_0)^2 - \sum_{i=1}^3 (\Lambda^i{}_0)^2 = 1 \implies (\Lambda^0{}_0)^2 \ge 1$$

Dengan demikian, berlaku $\Lambda^0{}_0 \ge 1$ atau $\Lambda^0{}_0 \le -1$. Karena $\det \Lambda$ dan tanda dari $\Lambda^0{}_0$ tidak dapat berubah secara kontinu, $O(1,3)$ terbagi menjadi **empat komponen tak-terhubung**:

| Komponen | $\det \Lambda$ | $\Lambda^0{}_0$ | Simetri Diskret yang Termuat | Subgrup? |
|:--------------|:-------------:|:-------------:|:--------------|:--------------|
| $SO^+(1,3)$ (*Proper Orthochronous*) | $+1$ | $\ge +1$ | Identitas $I$ (rotasi kontinu & *boost*) | **Ya** (*Normal subgroup*) |
| $SO^-(1,3)$ (*Improper Non-orthochronous*) | $+1$ | $\le -1$ | Gabungan $PT$ ($x^a \to -x^a$) | Tidak |
| $O^+(1,3) \setminus SO^+(1,3)$ (*Improper Orthochronous*) | $-1$ | $\ge +1$ | Paritas $P$: $\text{diag}(1, -1, -1, -1)$ | Tidak |
| $O^-(1,3) \setminus SO^+(1,3)$ (*Proper Non-orthochronous*) | $-1$ | $\le -1$ | Pembalikan waktu (*time reversal*) $T$: $\text{diag}(-1, 1, 1, 1)$ | Tidak |

- **Grup Lorentz terbatas** (*restricted Lorentz group*) $SO^+(1,3)$ merupakan komponen terhubung yang memuat elemen identitas. Setiap elemen $O(1,3)$ dapat diperoleh dengan mengalikan suatu elemen $SO^+(1,3)$ dengan $\{I, P, T, PT\}$.

------------------------------------------------------------------------

## 3. Aljabar Lie Lorentz $\mathfrak{so}(1,3)$

Untuk mempelajari transformasi kontinu dalam $SO^+(1,3)$, tinjau suatu transformasi infinitesimal di sekitar identitas:

$$\Lambda^a{}_b = \delta^a{}_b + \delta\varepsilon^a{}_b + \mathcal{O}(\delta\varepsilon^2)$$

Substitusi ekspresi ini ke dalam $\eta_{cd} \Lambda^c{}_a \Lambda^d{}_b = \eta_{ab}$ hingga orde pertama dalam $\delta\varepsilon$ mensyaratkan bahwa tensor berindeks bawah $\delta\varepsilon_{ab} = \eta_{ac}\delta\varepsilon^c{}_b$ bersifat antisimetrik:

$$\delta\varepsilon_{ab} = -\delta\varepsilon_{ba}$$

Suatu matriks antisimetrik $4 \times 4$ memiliki $\frac{4(4-1)}{2} = 6$ parameter riil independen:
- **3 sudut rotasi spasial** $\vec{\theta} = (\theta_1, \theta_2, \theta_3)$, yang diparameterisasi oleh $\delta\varepsilon_{ij} = -\epsilon_{ijk}\theta_k$.
- **3 *rapidity* *boost*** $\vec{\zeta} = (\zeta_1, \zeta_2, \zeta_3)$, yang diparameterisasi oleh $\delta\varepsilon_{0i} = -\delta\varepsilon_{i0} = -\zeta_i$ (atau $\delta\varepsilon^{0i} = \zeta_i$), dengan *rapidity* $\zeta$ terkait dengan kecepatan $v$ melalui $\tanh\zeta = v/c$.

### Generator dan Relasi Komutasi

Dalam mekanika kuantum, representasi grup Lorentz $SO^+(1,3)$ mengambil bentuk eksponensial:

$$\hat S(\Lambda) = \exp\left(\mathrm i \delta\varepsilon_{ab} \Sigma^{ab}\right) = \exp\left(\mathrm{i}\left(\vec{\theta}\cdot\vec{J} + \vec{\zeta}\cdot\vec{K}\right)\right)$$

dengan keenam generator terbagi menjadi:
- **Generator momentum sudut (rotasi):** $J^i = -\epsilon^{ijk} \Sigma^{jk}$
- **Generator *boost*:** $K^i = -2\Sigma^{0i}$

Konsisten dengan konvensi generator spin Dirac $\Sigma^{cd} = -\frac{\mathrm i}{8}\left[\gamma^{c}, \gamma^{d}\right]$, generator tensor kovarian $\Sigma^{ab} = -\Sigma^{ba}$ memenuhi **aljabar Lie Lorentz**:

$$[\Sigma^{ab}, \Sigma^{cd}] = \frac{\mathrm i}{2}\left(\eta^{ac} \Sigma^{bd} - \eta^{ad} \Sigma^{bc} - \eta^{bc} \Sigma^{ad} + \eta^{bd} \Sigma^{ac}\right)$$

Dalam suku-suku $\vec{J}$ dan $\vec{K}$, aljabar ini terurai menjadi tiga himpunan relasi komutasi:

$$\begin{aligned}
[J^i, J^j] &= \mathrm i\epsilon^{ijk} J^k \\
[J^i, K^j] &= \mathrm i\epsilon^{ijk} K^k \\
[K^i, K^j] &= -\mathrm i\epsilon^{ijk} J^k
\end{aligned}$$

Perhatikan dua konsekuensi fisis penting dari kurung komutator (*bracket*) ini:
1. $[J^i, K^j] = \mathrm i\epsilon^{ijk} K^k$ menunjukkan bahwa $\vec{K}$ bertransformasi sebagai 3-vektor di bawah rotasi spasial.
2. $[K^i, K^j] = -\mathrm i\epsilon^{ijk} J^k$ menunjukkan bahwa *boost* **tidak** membentuk subgrup tertutup—komposisi dua *boost* yang tidak kolinear menginduksi suatu rotasi spasial (yang merupakan asal mula **rotasi Wigner** dan **presesi Thomas**).

### Matriks Vektor $4 \times 4$ Eksplisit

Dalam representasi 4-vektor pendefinisi yang bekerja pada $x^a = (ct, x, y, z)^T$, *boost* murni sepanjang sumbu-sumbu koordinat dengan kecepatan $v$ ($\beta = v/c$, $\gamma = (1 - v^2/c^2)^{-1/2}$, $\cosh\zeta = \gamma$, $\sinh\zeta = \gamma\beta$) adalah:

$$\Lambda_{x}(\zeta) = \begin{pmatrix} \cosh\zeta & -\sinh\zeta & 0 & 0 \\ -\sinh\zeta & \cosh\zeta & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix} = \begin{pmatrix} \gamma & -\gamma v/c & 0 & 0 \\ -\gamma v/c & \gamma & 0 & 0 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}$$

$$\Lambda_{y}(\zeta) = \begin{pmatrix} \cosh\zeta & 0 & -\sinh\zeta & 0 \\ 0 & 1 & 0 & 0 \\ -\sinh\zeta & 0 & \cosh\zeta & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix} = \begin{pmatrix} \gamma & 0 & -\gamma v/c & 0 \\ 0 & 1 & 0 & 0 \\ -\gamma v/c & 0 & \gamma & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}$$

$$\Lambda_{z}(\zeta) = \begin{pmatrix} \cosh\zeta & 0 & 0 & -\sinh\zeta \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ -\sinh\zeta & 0 & 0 & \cosh\zeta \end{pmatrix} = \begin{pmatrix} \gamma & 0 & 0 & -\gamma v/c \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ -\gamma v/c & 0 & 0 & \gamma \end{pmatrix}$$

------------------------------------------------------------------------

## 4. Kompleksifikasi dan Dekomposisi $\mathfrak{su}(2) \oplus \mathfrak{su}(2)$

Karena $SO^+(1,3)$ bersifat non-kompak, grup ini tidak memiliki representasi uniter berdimensi hingga yang non-trivial (medan fisis bertransformasi di bawah representasi non-uniter berdimensi hingga, sedangkan keadaan kuantum satu-partikel bertransformasi di bawah representasi uniter berdimensi tak-hingga dari grup *Poincaré*).

Untuk mengklasifikasikan semua representasi tak-tereduksi (*irreducible representations*) berdimensi hingga dari $\mathfrak{so}(1,3)$, definisikan dua kombinasi linear kompleks dari generator-generatornya:

$$A_i = \frac{1}{2}(J^i + \mathrm i K^i), \qquad B_i = \frac{1}{2}(J^i - \mathrm i K^i)$$

Dengan menggunakan relasi komutasi Lorentz, diperoleh bahwa $\vec{A}$ dan $\vec{B}$ terpisah sepenuhnya (*decouple*) menjadi dua aljabar momentum sudut $\mathfrak{su}(2)$ yang saling independen:

$$[A_i, A_j] = \mathrm i\epsilon_{ijk} A_k, \qquad [B_i, B_j] = \mathrm i\epsilon_{ijk} B_k, \qquad [A_i, B_j] = 0$$

Di atas lapangan bilangan kompleks, aljabar Lie Lorentz isomorfik terhadap jumlah langsung (*direct sum*) dari dua aljabar $\mathfrak{su}(2)$:

$$\mathfrak{so}(1,3)_{\mathbb{C}} \cong \mathfrak{su}(2)_{\mathbb{C}} \oplus \mathfrak{su}(2)_{\mathbb{C}}$$

Akibatnya, setiap representasi tak-tereduksi berdimensi hingga dari grup Lorentz dilabeli secara unik oleh pasangan bilangan bulat setengah $(j_A, j_B)$ dengan $j_A, j_B \in \{0, \frac{1}{2}, 1, \frac{3}{2}, \dots\}$, yang memiliki dimensi kompleks $(2j_A + 1)(2j_B + 1)$. Di bawah transformasi dengan rotasi $\vec{\theta}$ dan *rapidity* $\vec{\zeta}$, suatu keadaan dalam $(j_A, j_B)$ bertransformasi sebagai:

$$D^{(j_A, j_B)}(\vec{\theta}, \vec{\zeta}) = \exp\left(\mathrm i \vec{J}^{(j_A)} \cdot (\vec{\theta} - \mathrm i\vec{\zeta})\right) \otimes \exp\left(\mathrm i \vec{J}^{(j_B)} \cdot (\vec{\theta} + \mathrm i\vec{\zeta})\right)$$

Perhatikan bahwa di bawah paritas $P$ ($\vec{J} \to +\vec{J}$, $\vec{K} \to -\vec{K}$), berlaku $\vec{A} \leftrightarrow \vec{B}$, yang mempertukarkan representasi: $(j_A, j_B) \leftrightarrow (j_B, j_A)$.

------------------------------------------------------------------------

## 5. $SL(2,\mathbb{C})$ dan Medan Fisis

Secara topologis, $SO^+(1,3) \cong \mathbb{R}^3 \times \mathbb{R}P^3$, yang terhubung ganda (*doubly connected*) (rotasi sebesar $2\pi$ tidak dapat dikontraksikan ke identitas, sedangkan rotasi sebesar $4\pi$ dapat dikontraksikan). Grup selimut universalnya (*universal covering group*) adalah $SL(2,\mathbb{C})$—grup matriks kompleks $2\times 2$ dengan determinan satu—melalui homomorfisme grup $2$-ke-$1$:

$$SL(2,\mathbb{C}) / \{\pm I_2\} \cong SO^+(1,3)$$

Secara eksplisit, sembarang 4-vektor $x^a = (ct, x, y, z)$ dapat dipetakan ke matriks Hermitian $2\times 2$ $X = x^a \sigma_a$ (di mana $\sigma_a = (I_2, \vec{\sigma})$ dengan matriks Pauli $\vec{\sigma}$):

$$X = \begin{pmatrix} ct + z & x - \mathrm i y \\ x + \mathrm i y & ct - z \end{pmatrix}, \qquad \det X = c^2 t^2 - x^2 - y^2 - z^2 = x_a x^a$$

Untuk sembarang $M \in SL(2,\mathbb{C})$, transformasi $X' = M X M^\dagger$ mempertahankan sifat Hermitian dan $\det X' = \det X$, sehingga menginduksi suatu transformasi unik $\Lambda(M) \in SO^+(1,3)$ dengan $\Lambda(-M) = \Lambda(M)$.

### Tabel Representasi Fisis Utama

| $(j_A, j_B)$ | Dimensi | Kandungan Spin ($j_A \otimes j_B$) | Objek Matematis & Medan Fisis |
|:-----------------|:-----------------:|:-----------------:|:-----------------|
| $(0,0)$ | $1$ | $0$ | **Skalar Lorentz**: Boson Higgs $\phi(x)$, medan Klein–Gordon |
| $(\frac{1}{2}, 0)$ | $2$ | $\frac{1}{2}$ | ***Left-handed Weyl spinor*** $\psi_L$: bertransformasi melalui $M \in SL(2,\mathbb{C})$ |
| $(0, \frac{1}{2})$ | $2$ | $\frac{1}{2}$ | ***Right-handed Weyl spinor*** $\psi_R$: bertransformasi melalui $(M^\dagger)^{-1}$ |
| $(\frac{1}{2}, 0) \oplus (0, \frac{1}{2})$ | $4$ | $\frac{1}{2} \oplus \frac{1}{2}$ | **Bispinor Dirac** $\Psi = \binom{\psi_L}{\psi_R}$: Fermion spin-$\frac{1}{2}$ invarian paritas (elektron, kuark). Generator spinnya adalah $\Sigma^{ab} = -\frac{\mathrm i}{8}[\gamma^a, \gamma^b]$. |
| $(\frac{1}{2}, \frac{1}{2})$ | $4$ | $1 \oplus 0$ | **Empat-vektor** (*four-vector*) $V^a$: Koordinat $x^a$, empat-momentum $P^a = (E/c, \vec{p})$, *gauge potential* $A^a$ |
| $(1, 0) \oplus (0, 1)$ | $6$ | $1 \oplus 1$ | **Tensor antisimetrik peringkat-2** $F^{ab}$: Tensor kuat medan elektromagnetik ($\vec{E}$ dan $\vec{B}$) |
| $(1, 1)$ | $9$ | $2 \oplus 1 \oplus 0$ | **Tensor simetrik *traceless* peringkat-2** $h_{ab}$: Perturbasi metrik terlinearisasi (graviton) |

------------------------------------------------------------------------

## 6. Kaitan dengan Grup *Poincaré*

Dalam mekanika kuantum relativistik dan teori medan kuantum, grup simetri penuh dari ruangwaktu Minkowski adalah **grup *Poincaré*** $ISO^+(1,3) = \mathbb{R}^{1,3} \rtimes SO^+(1,3)$, yang dibentuk melalui hasil kali semilangsung (*semi-direct product*) antara translasi ruangwaktu (yang dibangkitkan oleh operator empat-momentum $P^a$) dengan grup Lorentz.

Dengan mendefinisikan generator Lorentz total $M^{ab} = L^{ab} + 2\Sigma^{ab}$ (di mana faktor $2$ menyesuaikan normalisasi $\Sigma^{ab} = -\frac{\mathrm i}{8}[\gamma^a, \gamma^b]$), penambahan $P^a$ memperluas aljabar Lie Lorentz dengan relasi:

$$[P^a, P^b] = 0, \qquad [M^{ab}, P^c] = \mathrm i\left(\eta^{bc} P^a - \eta^{ac} P^b\right)$$

Sementara $SO^+(1,3)$ sendiri hanya memiliki dua invarian Casimir ($\vec{A}^2$ dan $\vec{B}^2$), grup *Poincaré* memiliki dua invarian Casimir fisis yang mengklasifikasikan seluruh partikel elementer (**klasifikasi Wigner**):
1. **Invarian massa:** $C_1 = P_a P^a = m^2 c^2$
2. **Invarian spin / helisitas:** $C_2 = W_a W^a = -m^2 c^2\hbar^2 s(s+1)$ (untuk $m > 0$), dengan $W_a = -\frac{1}{2}\epsilon_{abcd} M^{bc} P^d$ adalah **pseudovektor Pauli–Lubanski**.
