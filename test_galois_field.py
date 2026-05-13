"""
Тесты для конечных полей GF(2^m).
"""
import pytest
from src.galois_field import GF2m


class TestGF2m:
    """Тесты для класса GF2m."""

    def test_field_creation(self):
        """Тест создания поля."""
        field = GF2m(4)
        assert field.m == 4
        assert field.size == 16

    def test_addition(self):
        """Тест операции сложения (XOR)."""
        field = GF2m(4)

        # 5 XOR 3 = 6
        assert field.add(5, 3) == 6

        # a + 0 = a
        assert field.add(7, 0) == 7

        # a + a = 0
        assert field.add(5, 5) == 0

    def test_multiplication(self):
        """Тест операции умножения."""
        field = GF2m(4)

        # a * 0 = 0
        assert field.multiply(7, 0) == 0

        # a * 1 = a
        assert field.multiply(5, 1) == 5

        # Коммутативность
        a, b = 3, 5
        assert field.multiply(a, b) == field.multiply(b, a)

    def test_division(self):
        """Тест операции деления."""
        field = GF2m(4)

        # a / 1 = a
        assert field.divide(7, 1) == 7

        # a / a = 1
        assert field.divide(5, 5) == 1

        # (a * b) / b = a
        a, b = 3, 5
        product = field.multiply(a, b)
        assert field.divide(product, b) == a

        # Деление на ноль
        with pytest.raises(ZeroDivisionError):
            field.divide(5, 0)

    def test_power(self):
        """Тест возведения в степень."""
        field = GF2m(4)

        # a^0 = 1
        assert field.power(7, 0) == 1

        # a^1 = a
        assert field.power(7, 1) == 7

        # a^2 = a * a
        a = 5
        assert field.power(a, 2) == field.multiply(a, a)

    def test_inverse(self):
        """Тест нахождения обратного элемента."""
        field = GF2m(4)

        # a * a^{-1} = 1
        for a in range(1, field.size):
            inv_a = field.inverse(a)
            assert field.multiply(a, inv_a) == 1

        # Обратный для нуля не существует
        with pytest.raises(ZeroDivisionError):
            field.inverse(0)

    def test_alpha_powers(self):
        """Тест степеней примитивного элемента."""
        field = GF2m(4)

        # alpha^0 = 1
        assert field.alpha_power(0) == 1

        # alpha^{15} = 1 для GF(2^4) (порядок мультипликативной группы = 15)
        assert field.alpha_power(15) == 1

        # Все степени alpha от 0 до 14 различны
        powers = [field.alpha_power(i) for i in range(15)]
        assert len(set(powers)) == 15

    def test_log_alpha(self):
        """Тест дискретного логарифма."""
        field = GF2m(4)

        # log(alpha^i) = i
        for i in range(15):
            element = field.alpha_power(i)
            assert field.log_alpha(element) == i

        # log(0) не определен
        with pytest.raises(ValueError):
            field.log_alpha(0)

    def test_field_properties(self):
        """Тест свойств поля."""
        field = GF2m(3)

        # Ассоциативность сложения: (a + b) + c = a + (b + c)
        a, b, c = 2, 3, 5
        left = field.add(field.add(a, b), c)
        right = field.add(a, field.add(b, c))
        assert left == right

        # Ассоциативность умножения: (a * b) * c = a * (b * c)
        left = field.multiply(field.multiply(a, b), c)
        right = field.multiply(a, field.multiply(b, c))
        assert left == right

        # Дистрибутивность: a * (b + c) = a * b + a * c
        left = field.multiply(a, field.add(b, c))
        right = field.add(field.multiply(a, b), field.multiply(a, c))
        assert left == right

    def test_gf4_example(self):
        """Тест примера из лекции для GF(4)."""
        field = GF2m(2)

        # GF(4) = {0, 1, alpha, alpha+1}
        # alpha^2 + alpha + 1 = 0
        # Проверяем: alpha * (alpha + 1) = alpha^2 + alpha = 1

        alpha = field.alpha_power(1)  # alpha = 2 в двоичном представлении (10)
        alpha_plus_1 = field.add(alpha, 1)  # alpha + 1 = 3 (11)

        # alpha * (alpha + 1) должно быть = 1
        product = field.multiply(alpha, alpha_plus_1)
        assert product == 1

    def test_gf8_example(self):
        """Тест примера из лекции для GF(8)."""
        field = GF2m(3)

        # GF(8) имеет 7 ненулевых элементов
        # Примитивный элемент alpha имеет порядок 7

        # alpha^7 = 1
        assert field.alpha_power(7) == 1

        # Все степени alpha^i для i=0..6 различны и ненулевые
        powers = [field.alpha_power(i) for i in range(7)]
        assert len(set(powers)) == 7
        assert 0 not in powers

    def test_different_field_sizes(self):
        """Тест различных размеров полей."""
        for m in [2, 3, 4, 5, 6]:
            field = GF2m(m)
            expected_size = 2 ** m
            assert field.size == expected_size

            # Проверяем, что все ненулевые элементы образуют группу порядка 2^m - 1
            order = expected_size - 1
            alpha = field.alpha_power(1)
            assert field.power(alpha, order) == 1
