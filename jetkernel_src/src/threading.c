

//=========================================================================================
//                   THREADS HANDLER
//=========================================================================================
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <unistd.h>
#include "Blazar_SED.h"
#include <pthread.h>

// Persistent worker pool: N-1 helpers wait on a condition variable; the caller works too. Tasks (index ranges)
// are claimed from a shared counter, each task writes only its own output range, so results do not depend on
// which thread runs which task. Resized (helpers joined, thread-local IC tables freed) when the count changes.
static pthread_mutex_t pool_dispatch = PTHREAD_MUTEX_INITIALIZER;   // one job at a time
static pthread_mutex_t pool_mx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t pool_wake = PTHREAD_COND_INITIALIZER, pool_done = PTHREAD_COND_INITIALIZER;
static pthread_t *pool_th = NULL;
static unsigned int pool_n = 0, pool_running = 0, pool_next, pool_ntask, pool_gen = 0;
static int pool_quit = 0, pool_atexit = 0;
static void *(*pool_fn)(void *);
static struct j_args *pool_args;

static void pool_run_tasks(void) {   // pool_mx held on entry and exit
    while (pool_next < pool_ntask) {
        unsigned int i = pool_next++;
        pthread_mutex_unlock(&pool_mx);
        pool_fn(&pool_args[i]);
        pthread_mutex_lock(&pool_mx);
    }
}

static void *pool_worker(void *unused) {
    unsigned int seen = 0;
    pthread_mutex_lock(&pool_mx);
    for (;;) {
        while (!pool_quit && pool_gen == seen) pthread_cond_wait(&pool_wake, &pool_mx);
        if (pool_quit) break;
        seen = pool_gen;
        pool_running++;
        pool_run_tasks();
        if (--pool_running == 0) pthread_cond_signal(&pool_done);
    }
    pthread_mutex_unlock(&pool_mx);
    return NULL;
}

static void pool_stop(void) {   // pool_dispatch held (or at exit)
    unsigned int i;
    if (pool_n == 0) return;
    pthread_mutex_lock(&pool_mx);
    pool_quit = 1;
    pthread_cond_broadcast(&pool_wake);
    pthread_mutex_unlock(&pool_mx);
    for (i = 0; i < pool_n; i++) pthread_join(pool_th[i], NULL);
    free(pool_th);
    pool_th = NULL; pool_n = 0; pool_quit = 0;
}

static void pool_exit(void) { pool_stop(); }

static void pool_after_fork_child(void) {   // helper threads do not exist in a forked child
    pthread_mutex_init(&pool_dispatch, NULL);
    pthread_mutex_init(&pool_mx, NULL);
    pthread_cond_init(&pool_wake, NULL);
    pthread_cond_init(&pool_done, NULL);
    pool_th = NULL; pool_n = 0; pool_running = 0; pool_quit = 0;
}

// Runs the tasks on the caller plus (helpers) pool threads. Returns 0 if the pool is unavailable.
static int pool_execute(void *(*eval_j)(void *), struct j_args *args, unsigned int ntask) {
    unsigned int i, helpers = ntask - 1;
    pthread_mutex_lock(&pool_dispatch);
    if (!pool_atexit) { pthread_atfork(NULL, NULL, pool_after_fork_child); atexit(pool_exit); pool_atexit = 1; }
    if (pool_n != helpers) {
        pool_stop();
        pool_th = (pthread_t *) malloc(helpers * sizeof(pthread_t));
        if (pool_th == NULL) { pthread_mutex_unlock(&pool_dispatch); return 0; }
        for (i = 0; i < helpers; i++) {
            if (pthread_create(&pool_th[i], NULL, pool_worker, NULL) != 0) break;
            pool_n = i + 1;
        }
        if (pool_n != helpers) { pool_stop(); pthread_mutex_unlock(&pool_dispatch); return 0; }
    }
    pthread_mutex_lock(&pool_mx);
    pool_fn = eval_j; pool_args = args; pool_ntask = ntask; pool_next = 0; pool_gen++;
    pthread_cond_broadcast(&pool_wake);
    pool_run_tasks();
    while (pool_running > 0) pthread_cond_wait(&pool_done, &pool_mx);
    pthread_mutex_unlock(&pool_mx);
    pthread_mutex_unlock(&pool_dispatch);
    return 1;
}

void threaded_j_evaluation(struct blob * pt, void *(*eval_j)(void *data), 
    double * j_nu_array, double * nu_array, double nu_start, double nu_stop, unsigned int I_MAX, unsigned int N_THREADS){
    unsigned int THREAD, CHUNK_SIZE, NU_INT_MAX, ACTUAL_N_THREADS;
    
    unsigned int capped = N_THREADS;
    if (capped < 1) capped = 1;
    if (capped > I_MAX + 1) capped = I_MAX + 1;
    
    if (N_THREADS>1){
        CHUNK_SIZE= (I_MAX+1)/capped;
        CHUNK_SIZE = (CHUNK_SIZE + 7) & ~7;  // round up to multiple of 8

    }else{
        N_THREADS = 1;
        CHUNK_SIZE= 0;
    }

    // derive ACTUAL_N_THREADS based on chunk_size
    if (CHUNK_SIZE < 1) {
        ACTUAL_N_THREADS = 1;
    } else {
        unsigned int needed = (I_MAX + 1 + CHUNK_SIZE - 1) / CHUNK_SIZE;
        ACTUAL_N_THREADS = (capped < needed) ? capped : needed;
    }

    struct j_args *thread_args = (struct j_args*) malloc(ACTUAL_N_THREADS * sizeof(struct j_args));
    if (thread_args == NULL) {
        struct j_args args;
        args.blob_pt = pt;
        args.NU_INT_START = 0;
        args.NU_INT_STOP = I_MAX;
        args.nu_array = nu_array;
        args.j_array = j_nu_array;
        eval_j(&args);
        return;
    }

    if ((ACTUAL_N_THREADS < 2) ){
        THREAD =0 ;
        thread_args[THREAD].blob_pt = pt;
        thread_args[THREAD].NU_INT_START = 0;
        thread_args[THREAD].NU_INT_STOP =I_MAX;
        thread_args[THREAD].nu_array = nu_array;
        thread_args[THREAD].j_array = j_nu_array;
        if (pt->core.verbose>0) {
            printf("NO THREAD, nu_start_int=%d, nu_stop_int=%d\n",thread_args[0].NU_INT_START,thread_args[0].NU_INT_STOP);
        }
        eval_j(thread_args);
    }else{

        for (THREAD = 0; THREAD <ACTUAL_N_THREADS; THREAD++) {
            thread_args[THREAD].blob_pt = pt;
            thread_args[THREAD].NU_INT_START = (THREAD*CHUNK_SIZE);
            if (THREAD == ACTUAL_N_THREADS -1){
                NU_INT_MAX = I_MAX;
            }else{
                NU_INT_MAX = thread_args[THREAD].NU_INT_START + CHUNK_SIZE -1;
            }
            thread_args[THREAD].NU_INT_STOP = min(NU_INT_MAX,I_MAX);
            thread_args[THREAD].nu_array = nu_array;
            thread_args[THREAD].j_array = j_nu_array;
            if (pt->core.verbose>0) {
                printf("THREAD=%d, nu_start_int<=%d, nu_stop_int<=%d\n",THREAD,thread_args[THREAD].NU_INT_START,thread_args[THREAD].NU_INT_STOP);
            }
        }
        if (!pool_execute(eval_j, thread_args, ACTUAL_N_THREADS)) {   // no pool: run the same ranges here
            for (THREAD = 0; THREAD <ACTUAL_N_THREADS; THREAD++) eval_j(&thread_args[THREAD]);
        }
    }
    free(thread_args);
}
