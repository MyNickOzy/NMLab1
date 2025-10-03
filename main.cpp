#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <locale>
#include <limits>
#include "grid_generator.h"
#include "cubic_spline.h"
#include "finite_differences.h"
#include "functions.h"

using namespace std;

// Функция для исследования сплайна на вложенных сетках
void investigateSpline() {
    cout << "==================================================================" << endl;
    cout << "ИССЛЕДОВАНИЕ КУБИЧЕСКОГО СПЛАЙНА НА ВЛОЖЕННЫХ СЕТКАХ" << endl;
    cout << "==================================================================" << endl;

    double a = 0.06, b = 0.34;

    // Сетки с шагами h, h/2, h/4 (h ≈ 0.028)
    vector<double> stepSizes = { 0.028, 0.014, 0.007 };
    vector<int> segmentsList = { 10, 20, 40 };

    // Создаем 10 тестовых точек (не совпадающих с узлами)
    vector<double> testPoints;
    int numTestPoints = 10;
    for (int i = 0; i < numTestPoints; i++) {
        double point = a + (b - a) * (i + 0.3) / (numTestPoints + 1);
        testPoints.push_back(point);
    }

    for (size_t gridIdx = 0; gridIdx < segmentsList.size(); gridIdx++) {
        int segments = segmentsList[gridIdx];
        double currentStep = stepSizes[gridIdx];

        cout << "\n--- Сетка с шагом h = " << currentStep << " (сегментов: " << segments << ") ---" << endl;

        // Создаем равномерную сетку
        vector<double> grid = GridGenerator::generateUniformGrid(a, b, segments);
        vector<double> values;
        for (double x : grid) {
            values.push_back(TestFunctions::f(x));
        }

        // Строим сплайн
        CubicSpline spline(grid, values);

        // Вычисляем ошибки с высокой точностью
        double maxError = 0.0, maxError1 = 0.0, maxError2 = 0.0;

        cout << scientific << setprecision(6);
        cout << setw(10) << "x"
            << setw(15) << "f(x)" << setw(15) << "S(x)" << setw(15) << "|f-S|"
            << setw(15) << "f'(x)" << setw(15) << "S'(x)" << setw(15) << "|f'-S'|"
            << setw(15) << "f''(x)" << setw(15) << "S''(x)" << setw(15) << "|f''-S''|" << endl;
        cout << string(145, '-') << endl;

        for (double x : testPoints) {
            double exact = TestFunctions::f(x);
            double exact1 = TestFunctions::f_prime(x);
            double exact2 = TestFunctions::f_double_prime(x);

            double splineVal = spline.evaluate(x);
            double spline1 = spline.derivative1(x);
            double spline2 = spline.derivative2(x);

            // Абсолютные ошибки
            double error = fabs(exact - splineVal);
            double error1 = fabs(exact1 - spline1);
            double error2 = fabs(exact2 - spline2);

            maxError = max(maxError, error);
            maxError1 = max(maxError1, error1);
            maxError2 = max(maxError2, error2);

            cout << setw(10) << fixed << x << scientific
                << setw(15) << exact << setw(15) << splineVal << setw(15) << error
                << setw(15) << exact1 << setw(15) << spline1 << setw(15) << error1
                << setw(15) << exact2 << setw(15) << spline2 << setw(15) << error2 << endl;
        }

        cout << "\nМАКСИМАЛЬНЫЕ АБСОЛЮТНЫЕ ОШИБКИ:" << endl;
        cout << scientific << setprecision(10);
        cout << "d0 = " << maxError << " (функция)" << endl;
        cout << "d1 = " << maxError1 << " (первая производная)" << endl;
        cout << "d2 = " << maxError2 << " (вторая производная)" << endl;
    }
}

// Функция для задания 4 - сравнение методов вычисления производной
// Функция для задания 4 - сравнение методов вычисления производной
void compareDerivativeMethods() {
    cout << "\n\n==================================================================" << endl;
    cout << "ЗАДАНИЕ 4: СРАВНЕНИЕ МЕТОДОВ ВЫЧИСЛЕНИЯ ПРОИЗВОДНОЙ" << endl;
    cout << "==================================================================" << endl;

    double a = 0.06, b = 0.34;
    double testPoint = 0.2; // Середина отрезка
    double epsilon = 0.01;

    // Создаем сетку для вычисления разностных производных
    int segments = 20;
    vector<double> grid = GridGenerator::generateUniformGrid(a, b, segments);
    vector<double> values;
    for (double x : grid) {
        values.push_back(TestFunctions::f(x));
    }

    // Точное значение производной
    double exactDerivative = TestFunctions::f_prime(testPoint);
    double exactValue = TestFunctions::f(testPoint);

    // Вычисляем производные различными методами (с шагами из сетки)
    double leftDiff = FiniteDifferences::leftDifference(grid, values, testPoint);
    double rightDiff = FiniteDifferences::rightDifference(grid, values, testPoint);
    double centralDiff = FiniteDifferences::centralDifference(grid, values, testPoint);

    // Вычисляем производную с помощью сплайна
    CubicSpline spline(grid, values);
    double splineDerivative = spline.derivative1(testPoint);
    double splineValue = spline.evaluate(testPoint);

    // Получаем оптимальные шаги для конечных разностей
    double h_opt_central, h_opt_left, h_opt_right;
    FiniteDifferences::getOptimalSteps(testPoint, h_opt_central, h_opt_left, h_opt_right);

    cout << "Точка x = " << testPoint << " (середина отрезка [" << a << ", " << b << "])" << endl;
    cout << "Точное значение f(" << testPoint << ") = " << scientific << setprecision(15) << exactValue << endl;
    cout << "Точное значение f'(" << testPoint << ") = " << exactDerivative << endl;
    cout << "Значение сплайна S(" << testPoint << ") = " << splineValue << endl;
    cout << "Производная сплайна S'(" << testPoint << ") = " << splineDerivative << endl;
    cout << endl;

    cout << "ОПТИМАЛЬНЫЕ ШАГИ ДЛЯ КОНЕЧНЫХ РАЗНОСТЕЙ:" << endl;
    cout << "Центральные разности: h_opt = " << h_opt_central << endl;
    cout << "Левые разности: h_opt = " << h_opt_left << endl;
    cout << "Правые разности: h_opt = " << h_opt_right << endl;
    cout << endl;

    cout << "СРАВНЕНИЕ МЕТОДОВ:" << endl;
    cout << scientific << setprecision(10);
    cout << "Метод левых разностей:  " << leftDiff
        << " (ошибка: " << fabs(leftDiff - exactDerivative) << ")" << endl;
    cout << "Метод правых разностей: " << rightDiff
        << " (ошибка: " << fabs(rightDiff - exactDerivative) << ")" << endl;
    cout << "Метод центральных разностей: " << centralDiff
        << " (ошибка: " << fabs(centralDiff - exactDerivative) << ")" << endl;
    cout << "Кубический сплайн: " << splineDerivative
        << " (ошибка: " << fabs(splineDerivative - exactDerivative) << ")" << endl;

    // Определяем оптимальный метод
    vector<pair<double, string>> methods = {
        {fabs(leftDiff - exactDerivative), "Левые разности"},
        {fabs(rightDiff - exactDerivative), "Правые разности"},
        {fabs(centralDiff - exactDerivative), "Центральные разности"},
        {fabs(splineDerivative - exactDerivative), "Кубический сплайн"}
    };

    auto bestMethod = min_element(methods.begin(), methods.end());
    cout << "\nОПТИМАЛЬНЫЙ МЕТОД: " << bestMethod->second
        << " с абсолютной ошибкой " << bestMethod->first << endl;

    // Проверка точности
    if (bestMethod->first < epsilon) {
        cout << "o Требуемая точность e = " << epsilon << " ДОСТИГНУТА" << endl;
    }
    else {
        cout << "x Требуемая точность e = " << epsilon << " НЕ ДОСТИГНУТА" << endl;
    }
}

int main() {
    setlocale(LC_ALL, ""); // Русская локаль для вывода

    cout << "ЛАБОРАТОРНАЯ РАБОТА: КУБИЧЕСКИЕ СПЛАЙНЫ И ЧИСЛЕННОЕ ДИФФЕРЕНЦИРОВАНИЕ" << endl;
    cout << "Отрезок: [0.06, 0.34], тестовая функция: f(x) = sin(x)" << endl;
    cout << "Точные значения: f'(x) = cos(x), f''(x) = -sin(x)" << endl << endl;

    // Задание 1-3: Исследование сплайна
    investigateSpline();

    // Задание 4: Сравнение методов вычисления производной
    compareDerivativeMethods();

    cout << "\n\nРАБОТА ЗАВЕРШЕНА!" << endl;

    return 0;
}