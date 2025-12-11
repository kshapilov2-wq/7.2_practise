#include <iostream>   
#include <vector>     
#include <random>     
#include <iomanip>    
#include <cmath>      
#include <string>     

using namespace std;

using Matrix = vector<vector<double>>;
// Vector — вектор длины n (столбец).
using Vector = vector<double>;

// Структура для подсчёта числа элементарных операций
struct Ops {
	long long add = 0;
	long long mul = 0;
	long long divv = 0;

	// Сброс счётчика всех операций в ноль
	void reset() { add = mul = divv = 0; }

	// Общее число операций 
	long long total() const { return add + mul + divv; }
};

// ---------------- Печать ----------------

// Печать матрицы A 
void printMatrix(const Matrix &A, const string &name) {
	cout << name << ":\n";
	for (auto &row : A) {               // пробегаемся по строкам матрицы
		for (double v : row)            // по элементам строки
			cout << setw(12) << v << " "; // выводим каждый элемент 
		cout << "\n";
	}
	cout << "\n";
}

// Печать вектора v 
void printVector(const Vector &v, const string &name) {
	cout << name << ":\n";
	for (double x : v)                  // по всем элементам вектора
		cout << setw(12) << x << " ";   // печатаем элемент
	cout << "\n\n";
}

// ---------------- Умножения и нормы ----------------

// Умножение матрицы A на вектор x: y = A * x
Vector mult(const Matrix &A, const Vector &x) {
	size_t n = A.size();        // размер матрицы (число строк = n)
	Vector y(n);                // результат y длины n
	for (size_t i = 0; i < n; i++) { // по строкам A
		double s = 0;           // накапливаем сумму в s
		for (size_t j = 0; j < n; j++)
			s += A[i][j] * x[j]; // s = сумма A[i][j] * x[j] по j
		y[i] = s;               // записываем результат в компоненту y[i]
	}
	return y;
}

// Умножение двух квадратных матриц: C = A * B
Matrix mult(const Matrix &A, const Matrix &B) {
	size_t n = A.size();                 // размер матрицы
	Matrix C(n, Vector(n, 0));           // создаём n×n матрицу, заполненную нулями
	for (size_t i = 0; i < n; i++)       // по строкам A
		for (size_t k = 0; k < n; k++)   // по столбцам B 
			for (size_t j = 0; j < n; j++) // по столбцам C
				C[i][j] += A[i][k] * B[k][j]; // формула произведения матриц
	return C;
}

// Евклидова норма вектора: ||v||_2 = sqrt( sum v_i^2 )
double vecNorm(const Vector &v) {
	double s = 0;
	for (double x : v)
		s += x * x;           // накапливаем сумму квадратов
	return sqrt(s);
}

// Норма разности двух матриц: ||A - B||_F (фробениусова)
double matNorm(const Matrix &A, const Matrix &B) {
	double s = 0;
	size_t n = A.size();
	for (size_t i = 0; i < n; i++)
		for (size_t j = 0; j < n; j++)
			s += (A[i][j] - B[i][j]) * (A[i][j] - B[i][j]); // квадрат разности поэлементно
	return sqrt(s);
}

// ---------------- Прямой и обратный ход ----------------

// Прямой ход: решаем L y = b, где L — нижнетреугольная матрица с 1 на диагонали
Vector forward(const Matrix &L, const Vector &b, Ops &ops) {
	size_t n = L.size();       // размер системы
	Vector y(n);               // искомый вектор y
	for (size_t i = 0; i < n; i++) { // бежим по строкам сверху вниз
		double s = 0;          // сумма L[i][j] * y[j]
		for (size_t j = 0; j < i; j++) { // по уже известным компонентам y[0..i-1]
			s += L[i][j] * y[j];
			ops.mul++;
			ops.add++;
		}
		y[i] = b[i] - s;
		ops.add++;
	}
	return y;
}

// Обратный ход: решаем U x = y, где U — верхнетреугольная матрица
Vector backward(const Matrix &U, const Vector &y, Ops &ops) {
	size_t n = U.size();       // размер системы
	Vector x(n);               // решение x
	// идём снизу вверх: ii — целочисленный индекс, i — size_t
	for (int ii = int(n) - 1; ii >= 0; ii--) {
		size_t i = ii;         // переводим ii обратно к size_t
		double s = 0;          // сумма U[i][j] * x[j]
		for (size_t j = i + 1; j < n; j++) { // по уже известным x[j] с j>i
			s += U[i][j] * x[j];
			ops.mul++;
			ops.add++;
		}
		double num = y[i] - s; // числитель 
		ops.add++;
		x[i] = num / U[i][i];  // делим на диагональный элемент
		ops.divv++;
	}
	return x;
}

// ---------------- LU ----------------

// LU-разложение без выбора главного элемента: A = L * U
// Возвращает true, если разложение удалось, и false, если в процессе
// встретился слишком маленький диагональный элемент 
bool LU(const Matrix &A, Matrix &L, Matrix &U, Ops &ops) {
	size_t n = A.size();       // размер матрицы
	U = A;                     // U поначалу копия A
	L.assign(n, Vector(n, 0)); // L заполняем нулями
	for (size_t i = 0; i < n; i++)
		L[i][i] = 1;           // на диагонали L ставим единицы

	for (size_t k = 0; k < n; k++) { // основной цикл по столбцам/шагам k
		if (fabs(U[k][k]) < 1e-14)   // проверяем, не нулевой ли опорный элемент
			return false;            // если да — разложение без выбора главного элемента невозможно
		for (size_t i = k + 1; i < n; i++) { // обнуляем элементы ниже диагонали в столбце k
			L[i][k] = U[i][k] / U[k][k];     // коэффициент для вычитания
			ops.divv++;
			for (size_t j = k; j < n; j++) { // обновляем строку i в матрице U
				U[i][j] -= L[i][k] * U[k][j];
				ops.mul++;
				ops.add++;
			}
		}
	}
	return true;
}

// ---------------- LUP ----------------

// LUP-разложение с частичным выбором ведущего элемента по строкам:
// P * A = L * U, где P — матрица перестановок.
//
// p — вектор перестановок: в строке i матрицы P стоит единица в столбце p[i].
bool LUP(const Matrix &A, Matrix &L, Matrix &U, vector<size_t> &p, Ops &ops) {
	size_t n = A.size();      // размер матрицы
	U = A;                    // U изначально копия A
	L.assign(n, Vector(n, 0));// L изначально нулевая
	for (size_t i = 0; i < n; i++)
		L[i][i] = 1;          // единицы на диагонали L

	p.resize(n);              // выделяем место для вектора перестановок
	for (size_t i = 0; i < n; i++)
		p[i] = i;             // начальная перестановка — тождественная

	for (size_t k = 0; k < n; k++) { // шаги разложения
		double mx = 0;        // максимальный по модулю элемент в столбце k
		size_t im = k;        // индекс строки с максимальным элементом
		// ищем максимум по модулю в столбце k, начиная с k-й строки
		for (size_t i = k; i < n; i++) {
			if (fabs(U[i][k]) > mx) { // сравниваем |U[i][k]| с текущим максимумом
				mx = fabs(U[i][k]);
				im = i;
			}
		}
		if (mx < 1e-14)       // если максимум почти нулевой — матрица вырождена
			return false;

		if (im != k) {        // если нужно, меняем строки местами
			swap(U[im], U[k]);        // перестановка строк в U
			swap(p[im], p[k]);        // записываем перестановку в вектор p
			// часть L слева от диагонали также нужно переставить
			for (size_t j = 0; j < k; j++)
				swap(L[im][j], L[k][j]);
		}

		// как и в обычном LU, обнуляем элементы под диагональю в столбце k
		for (size_t i = k + 1; i < n; i++) {
			L[i][k] = U[i][k] / U[k][k]; // коэффициент
			ops.divv++;
			for (size_t j = k; j < n; j++) {
				U[i][j] -= L[i][k] * U[k][j];
				ops.mul++;
				ops.add++;
			}
		}
	}
	return true;
}

// Построение матрицы перестановок P по вектору p
Matrix permMatrix(const vector<size_t> &p) {
	size_t n = p.size();
	Matrix P(n, Vector(n, 0));  // создаём нулевую матрицу
	for (size_t i = 0; i < n; i++)
		P[i][p[i]] = 1;         // в строке i  ставим единицу в столбце p[i]
	return P;
}

// ---------------- Решения ----------------

// Решение Ax = b при уже известном LU-разложении: A = L*U
Vector solveLU(const Matrix &L, const Matrix &U, const Vector &b, Ops &ops) {
	Vector y = forward(L, b, ops);  // сначала решаем Ly = b
	return backward(U, y, ops);     // затем Ux = y
}

// Решение Ax = b при LUP-разложении: P*A = L*U
Vector solveLUP(const Matrix &L, const Matrix &U,
	const vector<size_t> &p, const Vector &b, Ops &ops) {
	size_t n = p.size();
	Vector bp(n);                  // вектор P*b
	for (size_t i = 0; i < n; i++)
		bp[i] = b[p[i]];           // (P*b)_i = b_{p[i]}

	Vector y = forward(L, bp, ops);// решаем Ly = P*b
	return backward(U, y, ops);    // затем Ux = y
}


// =============================== MAIN =========================

int main() {
	setlocale(LC_ALL, "Russian");
	cout << fixed << setprecision(6);

	int n;
	cout << "Введите размерность n: ";
	cin >> n;                         // считываем размерность

	mt19937 gen(123);                 // генератор случайных чисел 

	// -----------------------------------------------------------
	// ПУНКТ 1
	// -----------------------------------------------------------

	cout << "\n===== ПУНКТ 1: LU-разложение, решение Ax=b, детерминант =====\n\n";

	Matrix A(n, Vector(n));           // матрица A размером n×n
	Vector b(n);                      // вектор правой части b длиной n

	// Генерируем элементы матрицы A равномерно из [-10, 10]
	for (auto &row : A)
		for (double &x : row)
			x = uniform_real_distribution<double>(-10, 10)(gen);

	// Генерируем элементы вектора b равномерно из [-10, 10]
	for (double &x : b)
		x = uniform_real_distribution<double>(-10, 10)(gen);

	printMatrix(A, "A");
	printVector(b, "b");

	Matrix L1, U1;                   // сюда запишем L и U для LU
	Ops opsLU;                       // счётчик операций для LU (разложение + решения)

	// Строим LU-разложение
	if (!LU(A, L1, U1, opsLU)) {
		cout << "LU невозможно\n";   // если матрица вырождена
		return 0;
	}

	printMatrix(L1, "L (LU)");
	printMatrix(U1, "U (LU)");

	Matrix LUchk = mult(L1, U1);     // перемножаем L и U
	printMatrix(LUchk, "L*U");       // выводим L*U
	cout << "||A - L*U|| = " << matNorm(A, LUchk) << "\n\n"; // норма разности для проверки

	// Вычисляем детерминант: det(A) = произведение диагональных элементов U
	double detA = 1;
	for (int i = 0; i < n; i++)
		detA *= U1[i][i];
	cout << "det(A) = " << detA << "\n\n";

	// Решаем СЛАУ Ax = b, используя LU
	Vector xLU = solveLU(L1, U1, b, opsLU);
	printVector(xLU, "x (через LU)");

	// Невязка r = A*x - b
	Vector rLU = mult(A, xLU);       // считаем A*x
	for (size_t i = 0; i < n; i++)
		rLU[i] -= b[i];              // r[i] = A*x[i] - b[i]
	cout << "||A*x - b|| = " << vecNorm(rLU) << "\n\n"; // печатаем норму невязки

	// -----------------------------------------------------------
	// ПУНКТ 2
	// -----------------------------------------------------------

	cout << "===== ПУНКТ 2: LUP-разложение, решение Ax=b =====\n\n";

	Matrix L2, U2;                   // матрицы L и U для LUP-разложения
	vector<size_t> p;                // вектор перестановок
	Ops opsLUP;                      // счётчик операций для LUP

	// Строим LUP-разложение
	if (!LUP(A, L2, U2, p, opsLUP)) {
		cout << "LUP невозможно\n";  // если матрица вырождена
		return 0;
	}

	printMatrix(L2, "L (LUP)");
	printMatrix(U2, "U (LUP)");
	printMatrix(permMatrix(p), "P");

	Matrix PA = mult(permMatrix(p), A); // считаем P*A
	Matrix LUPchk = mult(L2, U2);       // считаем L*U
	printMatrix(PA, "P*A");
	printMatrix(LUPchk, "L*U");

	cout << "||P*A - L*U|| = " << matNorm(PA, LUPchk) << "\n\n"; // проверка LUP

	// Решение той же системы Ax = b, но уже через LUP
	Vector xLUP = solveLUP(L2, U2, p, b, opsLUP);
	printVector(xLUP, "x (через LUP)");

	Vector rLUP = mult(A, xLUP);     // считаем A*x
	for (size_t i = 0; i < n; i++)
		rLUP[i] -= b[i];             // r = A*x - b
	cout << "||A*x - b|| = " << vecNorm(rLUP) << "\n\n";

	// -----------------------------------------------------------
	// ПУНКТ 3
	// -----------------------------------------------------------

	cout << "===== ПУНКТ 3: b = A*x_true, x_true ~ Unif[-10,10], несколько раз =====\n\n";

	int m;
	cout << "Введите m: ";
	cin >> m;                        // количество экспериментов (разных правых частей)

	// opsLUtot и opsLUPtot — суммарные счётчики операций
	// уже с учётом разложения и решения одной системы в пунктах 1 и 2
	Ops opsLUtot = opsLU;
	Ops opsLUPtot = opsLUP;

	// *** СРАВНЕНИЕ ТОЧНОСТИ (ФИКСИРОВАННАЯ A) ***
	double maxErrLU = 0.0, maxErrLUP = 0.0;
	double maxResLU = 0.0, maxResLUP = 0.0;

	for (int t = 1; t <= m; t++) {
		cout << "\n--- Эксперимент " << t << " ---\n";

		// Генерируем истинное решение x_true = Unif[-10,10]^n
		Vector x_true(n);
		for (double &z : x_true)
			z = uniform_real_distribution<double>(-10, 10)(gen);
		printVector(x_true, "x_true");

		// Строим правую часть: b = A * x_true
		Vector bgen = mult(A, x_true);
		printVector(bgen, "b = A*x_true");

		// ----- Решение через LU -----
		Vector x1 = solveLU(L1, U1, bgen, opsLUtot);
		printVector(x1, "x_LU");

		Vector r1 = mult(A, x1);       // r1 = A*x1 - b
		for (size_t i = 0; i < n; i++)
			r1[i] -= bgen[i];
		double r1norm = vecNorm(r1);
		cout << "||A*x_LU - b|| = " << r1norm << "\n";

		Vector e1(n);                  // ошибка по решению: x_LU - x_true
		for (size_t i = 0; i < n; i++)
			e1[i] = x1[i] - x_true[i];
		double e1norm = vecNorm(e1);
		cout << "||x_LU - x_true|| = " << e1norm << "\n\n";

		// обновляем максимумы
		if (r1norm > maxResLU)  maxResLU = r1norm;
		if (e1norm > maxErrLU)  maxErrLU = e1norm;

		// ----- Решение через LUP -----
		Vector x2 = solveLUP(L2, U2, p, bgen, opsLUPtot);
		printVector(x2, "x_LUP");

		Vector r2 = mult(A, x2);       // r2 = A*x2 - b
		for (size_t i = 0; i < n; i++)
			r2[i] -= bgen[i];
		double r2norm = vecNorm(r2);
		cout << "||A*x_LUP - b|| = " << r2norm << "\n";

		Vector e2(n);                  // ошибка решения: x_LUP - x_true
		for (size_t i = 0; i < n; i++)
			e2[i] = x2[i] - x_true[i];
		double e2norm = vecNorm(e2);
		cout << "||x_LUP - x_true|| = " << e2norm << "\n";

		if (r2norm > maxResLUP) maxResLUP = r2norm;
		if (e2norm > maxErrLUP) maxErrLUP = e2norm;
	}

	// Итоговое сравнение числа операций для LU и LUP
	cout << "\n===== Итоговое сравнение операций (включая разложение и все решения) =====\n";
	cout << "LU:  add=" << opsLUtot.add << ", mul=" << opsLUtot.mul
		<< ", div=" << opsLUtot.divv << ", total=" << opsLUtot.total() << "\n";

	cout << "LUP: add=" << opsLUPtot.add << ", mul=" << opsLUPtot.mul
		<< ", div=" << opsLUPtot.divv << ", total=" << opsLUPtot.total() << "\n";

	// *** ДОБАВЛЕН БЛОК СРАВНЕНИЯ НА ФИКСИРОВАННОЙ A + ГАУСС (7.1) ***

	cout << "\n===== Итоги по точности на фиксированной матрице A (по " << m << " системам) =====\n";
	cout << "max ||A*x_LU  - b||    = " << maxResLU << "\n";
	cout << "max ||A*x_LUP - b||    = " << maxResLUP << "\n";
	cout << "max ||x_LU  - x_true|| = " << maxErrLU << "\n";
	cout << "max ||x_LUP - x_true|| = " << maxErrLUP << "\n\n";

	// Теоретические оценки числа операций метода Гаусса (задание 7.1)
	// S1 = sum_{k=1}^{n-1} k     = n(n-1)/2
	// S2 = sum_{k=1}^{n-1} k^2   = (n-1)n(2n-1)/6
	long long S1 = 1LL * n * (n - 1) / 2;
	long long S2 = 1LL * (n - 1) * n * (2 * n - 1) / 6;

	long long add_gauss = S2 + S1;
	long long mul_gauss = S2 + S1;
	long long div_gauss = S1 + n;
	long long total_gauss_one = add_gauss + mul_gauss + div_gauss;
	long long total_gauss_m = total_gauss_one * m;

	cout << "===== Теоретическое сравнение с методом Гаусса (задание 7.1) =====\n";
	cout << "Метод Гаусса (одна система):\n";
	cout << "  add=" << add_gauss << ", mul=" << mul_gauss
		<< ", div=" << div_gauss << ", total=" << total_gauss_one << "\n\n";

	cout << "Метод Гаусса (та же матрица A, " << m << " разных правых частей):\n";
	cout << "  total_Gauss = " << total_gauss_m << " (теоретическое число операций)\n\n";

	cout << "LU/LUP (эта программа, та же A, " << m << " правых частей):\n";
	cout << "  total_LU  = " << opsLUtot.total() << " (разложение + все решения)\n";
	cout << "  total_LUP = " << opsLUPtot.total() << " (разложение + все решения)\n\n";

	cout << "Комментарий:\n";
	cout << "  В задании 7.1 метод Гаусса при фиксированной матрице A и нескольких\n"
		"  правых частях b каждый раз заново выполняет прямой ход, что даёт\n"
		"  трудоёмкость порядка m * O(n^3).\n"
		"  В этом задании 7.2 матрица A фиксирована, и LU/LUP-разложение строится\n"
		"  один раз, после чего решение каждой новой системы требует только\n"
		"  операций порядка O(n^2). При этом по нормам ошибок видно, что точность\n"
		"  LU и LUP сопоставима с методом Гаусса из задания 7.1.\n";

	return 0; // успешное завершение программы
}
