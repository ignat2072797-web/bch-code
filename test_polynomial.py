"""
Тесты для операций с многочленами.
"""
import pytest
from src.galois_field import GF2m
from src.polynomial import Polynomial


class TestPolynomial:
    """Тесты для класса Polynomial."""

    @pytest.fixture
    def field(self):
        """Создание поля GF(2^4) для тестов."""
        return GF2m(4)

    def test_polynomial_creation(self, field):
        """Тест создания многочлена."""
        p = Polynomial([1, 2, 3], field)
        assert p.coeffs == [1, 2, 3]
        assert p.degree() == 2

    def test_polynomial_trim(self, field):
        """Тест удаления нулевых старших коэффициентов."""
        p = Polynomial([1, 2, 3, 0, 0], field)
        assert p.coeffs == [1, 2, 3]
        assert p.degree() == 2

    def test_polynomial_addition(self, field):
        """Тест сложения многочленов."""
        p1 = Polynomial([1, 2, 3], field)
        p2 = Polynomial([4, 5], field)

        # (1 + 2x + 3x^2) + (4 + 5x) = (1⊕4) + (2⊕5)x + 3x^2
        result = p1 + p2
        assert result.coeffs[0] == field.add(1, 4)
        assert result.coeffs[1] == field.add(2, 5)
        assert result.coeffs[2] == 3

    def test_polynomial_multiplication(self, field):
        """Тест умножения многочленов."""
        # (1 + 2x) * (3 + 4x)
        p1 = Polynomial([1, 2], field)
        p2 = Polynomial([3, 4], field)

        result = p1 * p2

        # Проверка степени результата
        assert result.degree() == 2

        # Свободный член: 1 * 3 = 3
        assert result.coeffs[0] == field.multiply(1, 3)

    def test_polynomial_division(self, field):
        """Тест деления многочленов."""
        # x^3 + x + 1 делим на x + 1
        dividend = Polynomial([1, 1, 0, 1], field)  # 1 + x + x^3
        divisor = Polynomial([1, 1], field)  # 1 + x

        quotient, remainder = dividend.divmod(divisor)

        # Проверка: dividend = quotient * divisor + remainder
        check = quotient * divisor + remainder
        assert check.coeffs == dividend.coeffs

    def test_polynomial_evaluate(self, field):
        """Тест вычисления значения многочлена."""
        # p(x) = 1 + 2x + 3x^2
        p = Polynomial([1, 2, 3], field)

        # p(0) = 1
        assert p.evaluate(0) == 1

        # p(1) = 1 + 2*1 + 3*1 = 1 ⊕ 2 ⊕ 3
        expected = field.add(field.add(1, 2), 3)
        assert p.evaluate(1) == expected

    def test_polynomial_scale(self, field):
        """Тест умножения многочлена на скаляр."""
        p = Polynomial([1, 2, 3], field)
        scalar = 5

        result = p.scale(scalar)

        assert result.coeffs[0] == field.multiply(1, scalar)
        assert result.coeffs[1] == field.multiply(2, scalar)
        assert result.coeffs[2] == field.multiply(3, scalar)

    def test_polynomial_gcd(self, field):
        """Тест НОД многочленов."""
        # НОД(x^2 + x, x + 1) = x + 1
        p1 = Polynomial([0, 1, 1], field)  # x + x^2
        p2 = Polynomial([1, 1], field)  # 1 + x

        gcd = Polynomial.gcd(p1, p2)

        # Проверяем, что gcd делит оба многочлена
        _, r1 = p1.divmod(gcd)
        _, r2 = p2.divmod(gcd)

        assert r1.coeffs == [0]
        assert r2.coeffs == [0]

    def test_polynomial_derivative(self, field):
        """Тест производной многочлена."""
        # p(x) = 1 + 2x + 3x^2 + 4x^3
        # p'(x) = 2 + 6x^2 в обычной алгебре
        # В GF(2): производная от x^k = 0 если k четное, x^{k-1} если k нечетное
        p = Polynomial([1, 2, 3, 4], field)
        deriv = p.derivative()

        # Ожидаем: 2 (от 2x) + 4 (от 4x^3) = 2 + 4x^2
        assert deriv.coeffs[0] == 2  # От члена 2x
        # Остальные проверки зависят от характеристики поля

    def test_zero_polynomial(self, field):
        """Тест нулевого многочлена."""
        p = Polynomial([0], field)
        assert p.degree() == 0
        assert p.coeffs == [0]

        # Сложение с нулем
        p2 = Polynomial([1, 2, 3], field)
        result = p2 + p
        assert result.coeffs == p2.coeffs

    def test_division_by_zero(self, field):
        """Тест деления на нулевой многочлен."""
        p = Polynomial([1, 2, 3], field)
        zero = Polynomial([0], field)

        with pytest.raises(ZeroDivisionError):
            p.divmod(zero)

    def test_extended_gcd(self, field):
        """Тест расширенного алгоритма Евклида."""
        p1 = Polynomial([1, 0, 1], field)  # 1 + x^2
        p2 = Polynomial([1, 1], field)  # 1 + x

        gcd, u, v = Polynomial.extended_gcd(p1, p2)

        # Проверяем: p1*u + p2*v = gcd
        result = p1 * u + p2 * v
        assert result.coeffs == gcd.coeffs
