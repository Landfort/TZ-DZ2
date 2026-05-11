#include<iostream>
#include<fstream>
#include<cmath>
#include <sstream>
#include <string>
using namespace std;

class TZ
{
public:

	double T;
	double Z;
	
	friend istream& operator>>(istream& in,TZ& obj)
	{
		char comma;
		in >> obj.T >> comma >> obj.Z;
		return in;
	}

	friend ostream& operator<<(ostream& out,TZ& obj)
	{
		out << "T = " << obj.T << endl;
		out << "Z = " << obj.Z << endl;
		return out;
	}
};

double X(int z)
{
	return log10(z);
}

pair<double, double> MHK_trim(const TZ* max,const int& max_cnt)
{
	double X_mid = 0;
	double T_mid = 0;
	double A_mid = 0, B_mid = 0, A_top = 0, A_bottom = 0;
	for (int i = 0; i < max_cnt; i++)
	{
		X_mid = X_mid + X(max[i].Z);
		T_mid = T_mid + max[i].T;
	}
	X_mid = X_mid / max_cnt;
	T_mid = T_mid / max_cnt;

	for (int i = 0; i < max_cnt; i++)
	{
		A_top = A_top + (X(max[i].Z) - X_mid) * (max[i].T - T_mid);
		A_bottom = A_bottom + (X(max[i].Z) - X_mid) * (X(max[i].Z) - X_mid);
	}
	A_mid = A_top / A_bottom;
	B_mid = T_mid - A_mid * X_mid;

	return make_pair(A_mid,B_mid);
}

string toNum(double value)
{
	stringstream ss;
	ss.precision(6);
	ss << fixed << value;
	string s = ss.str();
	for (char& c : s)
		if (c == '.') c = ',';
	return s;
}

void exportToCSV(const char* filename,
	const TZ* points, int N_all,
	const TZ* inliers, int N_in,
	double A_ransac, double B_ransac,
	double A_all, double B_all)
{
	ofstream out(filename);
	if (!out.is_open())
	{
		cout << "Ошибка создания файла " << filename << endl;
		return;
	}

	out << "T_изм;Z;X;Статус;T_RANSAC;Ошибка_R;T_МНК_все;Ошибка_М" << endl;

	for (int i = 0; i < N_all; i++)
	{
		double Xi = X(points[i].Z);
		double T_r = A_ransac * Xi + B_ransac;
		double T_m = A_all * Xi + B_all;

		bool is_inlier = false;
		for (int j = 0; j < N_in; j++)
		{
			if (fabs(points[i].T - inliers[j].T) < 1e-9 &&
				fabs(points[i].Z - inliers[j].Z) < 1e-9)
			{
				is_inlier = true;
				break;
			}
		}

		out << toNum(points[i].T) << ";"
			<< points[i].Z << ";" 
			<< toNum(Xi) << ";"
			<< (is_inlier ? "OK" : "ВЫБРОС") << ";"
			<< toNum(T_r) << ";"
			<< toNum(fabs(points[i].T - T_r)) << ";"
			<< toNum(T_m) << ";"
			<< toNum(fabs(points[i].T - T_m)) << endl;
	}

	out.close();
	cout << "Данные экспортированы в " << filename << endl;
}

int main()
{
	srand(time(nullptr));
	setlocale(LC_ALL, "Rus");
	ifstream file("Task2_data.csv");
	//file.open();
	int n = 51;
	TZ* mas = (TZ*)malloc(sizeof(TZ)*n);
	if (file.is_open())
	{
		for (int i = 0; i < n; i++)
		{
			file >> mas[i];
		}
	}
	file.close();
	//cout << mas[0];
	int iter = 0;
	double tresh = 0;
	
	cout << "Введите количество итераций метода RANSAC" << endl;
	cin >> iter;
	cout << "Введите порог ошибки в градусах" << endl;
	cin >> tresh;

	double A,B = 0;
	TZ TZ1, TZ2, TZj;
	TZ* max_inliers = (TZ*)malloc(sizeof(TZ) * n);
	TZ* inliers = NULL;
	int inliers_cnt = 0;
	int max_inliers_cnt = 0;

	for (int i = 0; i < iter; i++)
	{
		inliers = (TZ*)malloc(sizeof(TZ) * n);
		TZ1 = mas[rand() % n]; //rand()%(max-min+1)
		TZ2 = mas[rand() % n]; //rand()%(max-min+1)
		if (fabs(X(TZ1.Z) - X(TZ2.Z))>1e-9)
		{
			A = (TZ2.T - TZ1.T) / (X(TZ2.Z) - X(TZ1.Z));
			B = TZ1.T - (A * X(TZ1.Z));
			for (int j = 0; j < n; j++)
			{
				TZj = mas[j];
				if (fabs(TZj.T - (A * X(TZj.Z) + B)) < tresh)
				{
					inliers[inliers_cnt] = TZj;
					inliers_cnt++;
				}
			}
			if (inliers_cnt > max_inliers_cnt) {
				for (int k = 0; k < inliers_cnt; k++)
				{
					max_inliers[k] = inliers[k];
				}
				max_inliers_cnt = inliers_cnt;
			}
			inliers_cnt = 0;
			free(inliers);
		}
	}
	cout << "Количество выбросов: " << n - max_inliers_cnt << endl;
	
	pair<double, double> AB_RANSAC,AB_MHK;

	AB_RANSAC = MHK_trim(max_inliers, max_inliers_cnt);
	AB_MHK = MHK_trim(mas, n);

	exportToCSV("Result.csv", mas, n, max_inliers, max_inliers_cnt, AB_RANSAC.first, AB_RANSAC.second, AB_MHK.first, AB_MHK.second);

	return 0;
}