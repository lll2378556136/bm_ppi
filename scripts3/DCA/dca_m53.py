"""DCA core adapted from the user's M5.3 TensorFlow source and APC formula.

Preserves the supplied weighted-mean denominator, strict 80% neighbor rule,
4.5/sqrt(Meff) regularizer, 20-state coupling norm and float16 cross-chain
output. APC is applied only to that rectangular output, using float64 sums.
TensorFlow is imported lazily so post-processing and --help need only NumPy.
"""

import os

import numpy as np


ALPHABET = "ARNDCQEGHILKMFPSTWYV-"
METHOD = {
    "implementation": "user_M5.3_tf_compat_v1_v1",
    "alphabet": ALPHABET,
    "identity_cutoff": 0.8,
    "neighbor_comparison": ">",
    "identity_includes_gap": True,
    "regularization": "4.5/sqrt(sum(sequence_weights))",
    "covariance_denominator": "sum(w)-sqrt(mean(w))",
    "weighted_mean_denominator": "sum(w)-sqrt(mean(w))",
    "coupling_norm": "Frobenius norm over amino acid states 0..19",
    "raw_interchain_dtype": "float16",
    "apc_dtype": "float64",
    "apc_scope": "rectangular A-by-B matrix only",
    "pair_score": "maximum APC-corrected interchain entry",
    "threshold_comparison": ">",
}


class DCAFailure(ValueError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def cross_apc(raw):
    """D = S - outer(row_sums, column_sums)/sum(S), for cross-chain S."""
    scores = np.asarray(raw, dtype=np.float64)
    if scores.ndim != 2 or 0 in scores.shape:
        raise DCAFailure("APC_SHAPE", "cross-chain scores must be a nonempty matrix")
    if not np.all(np.isfinite(scores)) or np.any(scores < 0):
        raise DCAFailure("RAW_NONFINITE_OR_NEGATIVE", "raw coupling norms must be finite and nonnegative")
    row_sums = scores.sum(axis=1, dtype=np.float64)
    col_sums = scores.sum(axis=0, dtype=np.float64)
    total = scores.sum(dtype=np.float64)
    if not np.isfinite(total) or total <= 0:
        raise DCAFailure("APC_ZERO_OR_INVALID_TOTAL", "APC denominator is zero or nonfinite")
    corrected = scores - np.outer(row_sums / total, col_sums)
    if not np.all(np.isfinite(corrected)):
        raise DCAFailure("APC_NONFINITE", "APC produced nonfinite values")
    return corrected


def summarize(raw, threshold):
    corrected = cross_apc(raw)
    i, j = np.unravel_index(np.argmax(corrected), corrected.shape)
    score = float(corrected[i, j])
    return corrected, {
        "dca_score": score,
        "status": "PASS" if score > threshold else "BELOW_THRESHOLD",
        "pass_filter": int(score > threshold),
        "top_a_residue": int(i + 1),
        "top_b_residue": int(j + 1),
    }


class M53Engine:
    def __init__(self, device="gpu", threads=1):
        if device == "cpu":
            os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
        # GPU mode preserves Slurm's CUDA_VISIBLE_DEVICES allocation.
        os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
        import tensorflow as tensorflow
        self.tensorflow = tensorflow
        self.tf = tensorflow.compat.v1
        self.tf.disable_eager_execution()
        physical_gpus = tensorflow.config.list_physical_devices("GPU")
        if device == "gpu" and not physical_gpus:
            raise RuntimeError("GPU mode requested but TensorFlow detects no GPU; check the allocated environment")
        self.device, self.threads = device, threads
        self.session = None
        self._open()

    def _open(self):
        tf = self.tf
        self.graph = tf.Graph()
        with self.graph.as_default():
            self.x = tf.placeholder(tf.uint8, shape=(None, None), name="x")
            shape = tf.shape(self.x)
            nr, nc, ns = shape[0], shape[1], 21
            msa = tf.one_hot(self.x, ns, dtype=tf.float32)
            pair_identity = tf.tensordot(msa, msa, [[1, 2], [1, 2]])
            neighbors = pair_identity > tf.cast(nc, tf.float32) * 0.8
            weights = 1.0 / tf.reduce_sum(tf.cast(neighbors, tf.float32), axis=-1)
            self.meff = tf.reduce_sum(weights)
            features = tf.reshape(msa, (nr, nc * ns))
            denominator = tf.reduce_sum(weights) - tf.sqrt(tf.reduce_mean(weights))
            # Preserve the supplied mean formula, including its denominator.
            mean = tf.reduce_sum(features * weights[:, None], axis=0, keepdims=True) / denominator
            centered = (features - mean) * tf.sqrt(weights[:, None])
            covariance = tf.matmul(tf.transpose(centered), centered) / denominator
            covariance += tf.eye(nc * ns) * 4.5 / tf.sqrt(self.meff)
            inverse = tf.linalg.inv(covariance)
            couplings = tf.reshape(inverse, (nc, ns, nc, ns))
            self.norms = tf.sqrt(tf.reduce_sum(tf.square(couplings[:, :-1, :, :-1]), axis=(1, 3)))
            self.norms *= 1 - tf.eye(nc)
        config = tf.ConfigProto(
            intra_op_parallelism_threads=self.threads,
            inter_op_parallelism_threads=1,
            allow_soft_placement=False,
            gpu_options=tf.GPUOptions(per_process_gpu_memory_fraction=0.95, allow_growth=True),
        )
        if self.device == "cpu":
            config.device_count["GPU"] = 0
        self.session = tf.Session(graph=self.graph, config=config)

    def score(self, msa, length_a):
        msa = np.asarray(msa)
        if msa.ndim != 2 or msa.shape[0] < 2 or not 0 < length_a < msa.shape[1]:
            raise DCAFailure("MSA_SHAPE", "need at least two sequences and two nonempty chain blocks")
        if msa.dtype != np.uint8 or np.any(msa > 20):
            raise DCAFailure("MSA_ENCODING", "expected uint8 states 0..20")
        norms, meff = self.session.run([self.norms, self.meff], {self.x: msa})
        if not np.isfinite(meff) or meff <= 0:
            raise DCAFailure("MEFF_NONFINITE", "sequence-weight sum is nonfinite or nonpositive")
        with np.errstate(over="raise", invalid="raise"):
            raw = norms[:length_a, length_a:].astype(np.float16)
        if not np.all(np.isfinite(raw)):
            raise DCAFailure("RAW_NONFINITE", "TensorFlow produced nonfinite interchain scores")
        return raw, float(meff)

    def reset(self):
        self.close()
        self._open()

    def close(self):
        if self.session is not None:
            self.session.close()
            self.session = None
