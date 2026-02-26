#include <mpi.h>
#include <iostream>

int main(int argc, char* argv[]) {
    MPI_Init(&argc, &argv);

    int myid, numprocs;
    int namelen;
    char processor_name[MPI_MAX_PROCESSOR_NAME];
    MPI_Comm_rank(MPI_COMM_WORLD, &myid);
    MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
    MPI_Get_processor_name(processor_name,&namelen);
    
    const int TOTAL = 1000;

    // 计算每个进程要处理的数的区间，使得负载尽量均衡
    int base = TOTAL / numprocs;           // 每个进程至少处理 base 个数
    int rem  = TOTAL % numprocs;            // 剩余需均匀分配给前 rem 个进程

    int start, end;
    if (myid < rem) {
        // 前 rem 个进程多分配 1 个数
        start = myid * (base + 1) + 1;
        end   = start + (base + 1) - 1;
    } else {
        // 后面的进程只分配 base 个数
        start = rem * (base + 1) + (myid - rem) * base + 1;
        end   = start + base - 1;
    }

    // 局部和
    long long local_sum = 0;
    for (int i = start; i <= end; ++i) {
        local_sum += i;
    }
    std::cout << "local sum is " << local_sum << " Process " << myid << " of "<< numprocs << " on " << processor_name << std::endl;
    
    // 归约
    long long global_sum = 0;
    MPI_Reduce(&local_sum, &global_sum, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

    // 由进程 0 打印最终结果
    if (myid == 0) {
        std::cout << "Sum of integers from 1 to " << TOTAL
                  << " using " << numprocs << " processes = "
                  << global_sum << std::endl;
    }

    MPI_Finalize();
    return 0;
}
