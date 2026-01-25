import math
import random
import time


def sieve_of_eratosthenes(limit):
    """
    埃拉托斯特尼筛法（Sieve of Eratosthenes）
    时间复杂度：O(n log log n)
    空间复杂度：O(n)
    适用于：查找较小范围内的所有质数
    """
    if limit < 2:
        return []
    
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    
    for i in range(2, int(math.isqrt(limit)) + 1):
        if sieve[i]:
            sieve[i*i : limit+1 : i] = [False] * len(sieve[i*i : limit+1 : i])
    
    primes = [i for i, is_prime in enumerate(sieve) if is_prime]
    return primes


def euler_sieve(limit):
    """
    欧拉筛（线性筛）
    时间复杂度：O(n)
    空间复杂度：O(n)
    适用于：高效查找较大范围内的所有质数
    """
    if limit < 2:
        return []
    
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    primes = []
    
    for i in range(2, limit + 1):
        if sieve[i]:
            primes.append(i)
        for p in primes:
            if i * p > limit:
                break
            sieve[i * p] = False
            if i % p == 0:
                break
    
    return primes


def is_prime_miller_rabin(n):
    """
    米勒-拉宾素性检验（Miller-Rabin primality test）
    时间复杂度：O(k log³ n)
    准确度：对于n < 2^64，使用特定基数集合可保证100%准确
    适用于：检查单个大数字是否为质数
    """
    if n <= 1:
        return False
    elif n <= 3:
        return True
    elif n % 2 == 0:
        return False
    
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    
    # 对于n < 2^64，使用以下基数可以保证准确性
    bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    
    for a in bases:
        if a >= n:
            continue
        
        x = pow(a, d, n)
        
        if x == 1 or x == n - 1:
            continue
        
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    
    return True


def is_prime_hybrid(n, small_primes):
    """
    混合质数检查方法
    先使用小质数表快速排除，再使用米勒-拉宾检验
    """
    if n <= 1:
        return False
    elif n <= small_primes[-1]:
        return n in small_primes
    
    # 先用小质数快速排除
    for p in small_primes:
        if n % p == 0:
            return False
    
    # 再用米勒-拉宾检验
    return is_prime_miller_rabin(n)


def pollards_rho(n):
    """
    Pollard's Rho算法 - 快速因数分解
    时间复杂度：O(n^(1/4))
    适用于：分解大合数
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    if n % 5 == 0:
        return 5
    
    while True:
        c = random.randint(1, n - 1)
        f = lambda x: (pow(x, 2, n) + c) % n
        x, y, d = 2, 2, 1
        
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = math.gcd(abs(x - y), n)
        
        if d != n:
            return d


def factorize(n, small_primes):
    """
    质因数分解
    使用Pollard's Rho算法结合米勒-拉宾检验
    
    Args:
        n: 要分解的数字
        small_primes: 小质数表，用于快速排除小因数
    
    Returns:
        dict: 质因数及其指数的字典
    """
    factors = {}
    
    def _factorize(n):
        if n == 1:
            return
        if n <= small_primes[-1]:
            # 对于小数字，直接检查是否为质数
            if is_prime_miller_rabin(n):
                factors[n] = factors.get(n, 0) + 1
            else:
                # 尝试用小质数分解
                for p in small_primes:
                    if n % p == 0:
                        factors[p] = factors.get(p, 0) + 1
                        _factorize(n // p)
                        break
            return
        
        # 对于大数字，使用米勒-拉宾检验
        if is_prime_miller_rabin(n):
            factors[n] = factors.get(n, 0) + 1
        else:
            # 使用Pollard's Rho算法找到一个因数
            d = pollards_rho(n)
            _factorize(d)
            _factorize(n // d)
    
    if n <= 1:
        return factors
    
    _factorize(n)
    return factors


def format_factorization(factors):
    """
    将质因数分解结果格式化为字符串
    
    Args:
        factors: 质因数字典
    
    Returns:
        str: 格式化的分解结果
    """
    if not factors:
        return "1"
    
    parts = []
    for prime in sorted(factors.keys()):
        exponent = factors[prime]
        if exponent == 1:
            parts.append(str(prime))
        else:
            parts.append(f"{prime}^{exponent}")
    
    return " × ".join(parts)


def find_primes_in_range(start, end):
    """
    查找指定范围内的所有质数（支持16位数范围）
    根据范围大小选择合适的算法
    """
    start = max(2, start)
    primes = []
    
    # 对于16位数范围，始终使用分段筛法
    # 先生成小质数表
    sqrt_end = int(math.isqrt(end))
    small_primes = euler_sieve(sqrt_end)
    
    # 分段筛法
    segment_size = 10**6  # 每段处理100万个数字
    
    for low in range(start, end + 1, segment_size):
        high = min(low + segment_size - 1, end)
        segment = [True] * (high - low + 1)
        
        for p in small_primes:
            # 找到第一个大于等于low的p的倍数
            start_idx = max(p*p, ((low + p - 1) // p) * p)
            for i in range(start_idx, high + 1, p):
                segment[i - low] = False
        
        # 收集当前段的质数
        for i in range(high - low + 1):
            if segment[i]:
                num = low + i
                if num >= start and num <= end:
                    primes.append(num)
    
    return primes


def check_16_digit_primes():
    """
    检查16位数范围内的质数
    """
    print("=" * 60)
    print("16位数质数检测演示")
    print("=" * 60)
    
    # 生成小质数表用于混合检查
    small_primes = euler_sieve(10**6)  # 生成100万以内的所有质数
    print(f"\n已生成{len(small_primes)}个小质数（用于快速排除）")
    
    # 测试一些16位数
    test_numbers = [
        1000000000000001,  # 10^15 + 1（不是质数）
        1000000000000037,  # 10^15 + 37（已知质数）
        1000000000000099,  # 10^15 + 99（不是质数）
        9999999999999937,  # 接近10^16的质数
        1234567890123457,  # 随机16位数
    ]
    
    print("\n测试16位数的质数检测：")
    for num in test_numbers:
        start_time = time.time()
        result = is_prime_hybrid(num, small_primes)
        end_time = time.time()
        status = "质数" if result else "非质数"
        print(f"{num}: {status} (耗时: {end_time - start_time:.6f}秒)")
    
    # 质因数分解演示
    print("\n" + "=" * 60)
    print("质因数分解演示")
    print("=" * 60)
    
    factorization_tests = [
        123456789,  # 小数字
        1000000000000000,  # 10^15
        1000000000000001,  # 10^15 + 1
        1234567890123456789,  # 19位数
    ]
    
    for num in factorization_tests:
        print(f"\n分解数字: {num}")
        start_time = time.time()
        factors = factorize(num, small_primes)
        end_time = time.time()
        
        if not factors:
            print(f"结果: 1")
        else:
            formatted = format_factorization(factors)
            print(f"结果: {formatted}")
            
            # 验证分解结果
            product = 1
            for prime, exponent in factors.items():
                product *= prime ** exponent
            print(f"验证: {product == num}")
        
        print(f"耗时: {end_time - start_time:.6f}秒")
    
    # 查找范围内的16位质数
    print("\n查找10^15到10^15+1000之间的质数：")
    start_range = 10**15
    end_range = start_range + 1000
    
    start_time = time.time()
    primes = find_primes_in_range(start_range, end_range)
    end_time = time.time()
    
    print(f"在{start_range}到{end_range}之间找到{len(primes)}个质数：")
    print(", ".join(map(str, primes)))
    print(f"\n查找耗时: {end_time - start_time:.6f}秒")
    
    # 性能测试
    print("\n" + "=" * 60)
    print("性能测试：检查100个随机16位数")
    print("=" * 60)
    
    random_primes = []
    start_time = time.time()
    
    for _ in range(100):
        num = random.randint(10**15, 10**16 - 1)
        if is_prime_hybrid(num, small_primes):
            random_primes.append(num)
    
    end_time = time.time()
    
    print(f"\n在100个随机16位数中找到{len(random_primes)}个质数")
    print(f"平均每个数字检查耗时: {(end_time - start_time)/100:.6f}秒")
    
    if random_primes:
        print("\n找到的部分16位质数：")
        for p in random_primes[:10]:
            print(p)


if __name__ == "__main__":
    # 先演示基础算法
    print("=" * 60)
    print("基础质数算法演示")
    print("=" * 60)
    
    # 欧拉筛 vs 埃氏筛
    limit = 10**6
    
    start_time = time.time()
    primes_euler = euler_sieve(limit)
    euler_time = time.time() - start_time
    
    start_time = time.time()
    primes_eratosthenes = sieve_of_eratosthenes(limit)
    eratosthenes_time = time.time() - start_time
    
    print(f"\n生成100万以内的质数：")
    print(f"欧拉筛：{len(primes_euler)}个质数，耗时{euler_time:.4f}秒")
    print(f"埃氏筛：{len(primes_eratosthenes)}个质数，耗时{eratosthenes_time:.4f}秒")
    print(f"欧拉筛速度提升：{(eratosthenes_time/euler_time - 1)*100:.1f}%")
    
    # 检查16位数质数
    check_16_digit_primes()
    
    print("\n" + "=" * 60)
    print("所有测试完成！")
    print("=" * 60)