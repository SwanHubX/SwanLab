# ADR 0002 · 分开管理 Run 生命周期与日志写入

## 背景

调用 `log(flush=True)` 的线程需要等待消费者提交记录。消费者会执行用户的 `on_scalar_flush` 回调。若调用方持有写入锁，回调又调用 `define_metric()` 请求同一把锁，两个线程就会互相等待。把锁换成可重入锁只能解决同一线程的嵌套调用。

退出也有类似风险。`finish()` 需要等待异步任务和消费者结束。此时若回调也等待生命周期锁，或事件循环同步等待自己尚未运行的任务，退出便无法完成。若过早放行下一次初始化，旧 Run 清理时又可能清掉新 Run 的全局实例和钩子。

## 决策

1. [生命周期锁](../../swanlab/sdk/internal/run/lifecycle.py) 串行执行初始化、重新初始化和退出。构造与清理期间禁止回调嵌套启动或结束 Run。仅初始化回调所在的线程能取得待启动实例，用来设置配置、定义指标或登记文件。组件启动和[配置合并](../../swanlab/sdk/internal/run/setup.py)都成功后才公开实例并接受日志。
2. [命令入口](../../swanlab/sdk/cmd/run.py) 为普通写入取一次 Run 引用。[实例方法](../../swanlab/sdk/internal/run/__init__.py) 在该实例的锁内复查状态并提交事件，释放锁后才等待 flush。退出先在实例锁内停止接受新写入，再在锁外等待已有任务和消费者。
3. [工作线程和协程](../../swanlab/sdk/internal/bus/worker.py) 在尝试获取生命周期锁前拒绝可能等待自身的命令。专用线程用线程局部变量保留身份，协程在任务上下文中记录身份。消费者回调通过[事件发射器](../../swanlab/sdk/internal/bus/emitter.py) 入队时只尝试一次，队列已满即报错。
4. 普通线程上的重复退出等待前一次清理结束。事件循环不能阻塞在其他线程持有的生命周期锁上，也不能同步等待同一循环中尚未完成的任务。调用方可先用 `await asyncio.wrap_future(future)` 等待每个异步日志任务，再由主线程结束 Run。
5. [异步日志](../../swanlab/sdk/internal/run/components/asynctask/__init__.py)收到取消请求后向底层任务传递取消信号。协程执行完清理逻辑后才解除退出等待，防止旧任务把记录写入下一次运行。异线程退出时保留不引用 Run 的信号转发器，由主线程在下次初始化时复用，或在收到信号时恢复原处理器。

## 取舍

回调可在运行期间定义指标，外层训练代码负责结束 Run。已绑定旧 Run 的写入在该实例结束后应当失败，避免误写下一次运行。flush 等待消费者尝试提交此前的记录，云端是否接收还取决于[在线恢复策略](0003-online-recovery.md)。

## 验证

[初始化测试](../../tests/unit/sdk/cmd/init/test_init_lifecycle_e2e.py)验证回调可用范围和配置失败回滚。[独立进程测试](../../tests/unit/sdk/cmd/run/test_log_flush_e2e.py)用事件控制回调、重复退出和重新初始化的顺序，给子进程设定超时以捕获死锁。[异步测试](../../tests/unit/sdk/cmd/run/test_async_log_e2e.py)覆盖同一事件循环内的等待限制。[取消测试](../../tests/unit/sdk/cmd/run/test_async_log_cancel_e2e.py)读回前后两次运行的记录，验证写入隔离。[队列测试](../../tests/unit/sdk/internal/bus/test_emitter.py)覆盖消费者在满队列中重入的情况。
