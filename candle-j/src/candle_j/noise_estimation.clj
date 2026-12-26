(ns candle-j.noise-estimation
  (:require [tech.v3.tensor :as dtt]
            [tech.v3.datatype :as dtype]
            [tech.v3.datatype.functional :as dfn]
            [tech.v3.datatype.statistics :as stats]
            [tech.v3.parallel.for :as pfor])
  (:import [ij.plugin.filter RankFilters]))

(def analysis-filter (double-array
                      [0 0 -0.08838834764832 -0.08838834764832 0.69587998903400 -0.69587998903400 0.08838834764832 0.08838834764832 0.01122679215254 -0.01122679215254]))

(defn zero-clamping [image]
  (let [min (stats/min image)]
    (if (< min 0)
      (dfn/- image min)
      image)))

(defn- next-pow-2 ^long [^long val]
  (if (zero? val) 0 (loop [retval 1]
                      (if (and (< retval val) (not= val 0))
                        (recur (bit-shift-left retval 1))
                        retval))))

(defn compute-median [input]
  (first (stats/percentiles input [50] {:estimation-type :r7})))

(defn get-padded-dimension [dimension]
  (next-pow-2 dimension))

(defn get-padded-dimensions [dimensions]
  (mapv get-padded-dimension dimensions))

(defn zero-padding [image]
  (let [dimensions (dtype/shape image)
        padded-dimensions (get-padded-dimensions dimensions)]
    (if (= dimensions padded-dimensions)
      image  ; Return original image if no padding needed
      (let [new-tensor (dtt/new-tensor padded-dimensions {:datatype (dtype/elemwise-datatype image)})]
        (dtt/tensor-copy! image (dtt/select new-tensor (range (dimensions 0)) (range (dimensions 1)) (range (dimensions 2))))
        new-tensor))))


(defn analysis-filter-along-first-dimension [input]
  (let [[a b c] (dtype/shape input)
        a (long a)
        b      (long b)
        c      (long c)
        stride (* b c)
        mask (dec a)
        output (dtt/new-tensor [(quot a 2) b c] {:datatype :float32})
        src (dtype/->buffer input)
        dst (dtype/->buffer output)
        ^doubles filter analysis-filter]
    (pfor/indexed-map-reduce
     (* (quot a 2) b)
     (fn [first-row nrows]
       (let [first-row (long first-row)
             offsets (long-array 10)]
         (dotimes [local-row nrows]
           (let [row (+ first-row local-row)
                 m (quot row b)
                 row-start (* (rem row b) c)
                 start (+ (* m 2) -4)
                 output-start (* m stride)]
             (dotimes [r 10]
               (aset-long offsets r
                          (* (bit-and (+ start r) mask) stride)))
             (dotimes [j c]
               (let [base (+ row-start j)
                     sum (loop [r 2
                                total 0.0]
                           (if (< r 10)
                             (let [index (+ base (aget offsets r))
                                   signal (.readDouble src index)
                                   weight (aget filter r)] (recur (inc r) (+ total (* signal weight)))) total))]
                 (.writeDouble dst (+ base output-start) sum))))))))
    output))


(defn apply-analysis-filter [image]
  (-> image
      analysis-filter-along-first-dimension
      (dtt/transpose [1 0 2])
      dtt/clone
      analysis-filter-along-first-dimension
      (dtt/transpose [2 1 0])
      dtt/clone
      analysis-filter-along-first-dimension
      (dtt/transpose [1 2 0])))

(defn crop-hhh [hhh original-dimensions]
  (let [[a b c] (mapv #(quot (inc %) 2) original-dimensions)]
    (dtt/select hhh
                (range a)
                (range b)
                (range c))))

(defn estimate-global-sigma [magnitudes]
  (/ (double (compute-median magnitudes)) 0.6745))

(defn wrapped-indices [n ps]
  (mapv #(mod % n) (range (- ps) (+ n ps))))

(defn circular-padding [magnitudes ps]
  (let [[_ y x] (dtype/shape magnitudes)]
    (dtt/select magnitudes
                :all
                (wrapped-indices y ps)
                (wrapped-indices x ps))))

(defn estimate-local-sigma [magnitudes ps]
  (let [[z y x] (dtype/shape magnitudes)
        z (long z)
        y (long y)
        x (long x)
        ps (long ps)
        side (inc (* 2 ps))
        area (* side side)
        mid (quot area 2)
        row-stride (+ x (* 2 ps))
        plane-stride (* (+ y (* 2 ps)) row-stride)
        ^floats src (dtype/->float-array
                     (circular-padding magnitudes ps))
        dst (float-array (* z y x))]

    (pfor/indexed-map-reduce
     (* z y)
     (fn [first-row nrows]
       (let [first-row (long first-row)
             window (float-array area)]
         (dotimes [r nrows]
           (let [row (+ first-row r)
                 k (quot row y)
                 i (rem row y)
                 input-start (+ (* k plane-stride) (* i row-stride))
                 output-start (* row x)]

             (dotimes [j x]
               (dotimes [u side]
                 (let [src-row (+ input-start (* u row-stride) j)
                       window-row (* u side)]
                   (System/arraycopy src src-row window window-row side)))
               (aset dst (+ output-start j) (float (/ (double (RankFilters/findNthLowestNumber
                                                               window (int area) (int mid))) 0.6745)))))))))

    (dtt/reshape dst [z y x])))

(defn upsample-sigma-map [local-sigma global-sigma [z y x :as dims]]
  (let [[_ h w] (dtype/shape local-sigma)
        h (long h)
        w (long w)
        y (long y)
        x (long x)
        sigma (float global-sigma)
        ^floats src (dtype/->float-array local-sigma)
        output (dtt/native-tensor dims :float32 {:uninitialized? true})
        ^tech.v3.datatype.Buffer dst (dtype/->buffer output)]
    (pfor/parallel-for row (* z y)
                       (let [k (quot row y)
                             i (rem row y)
                             src-row (* (+ (* (quot k 2) h) (quot i 2)) w)
                             dst-row (* row x)]
                         (dotimes [j x]
                           (let [val (aget src (+ src-row (quot j 2)))]
                             (.writeDouble dst (+ dst-row j)
                                           (Math/max sigma val))))))
    output))

(defn estimate-noise [image ps]
  (let [dimensions (dtype/shape image)
        magnitudes (-> image
                       zero-clamping
                       zero-padding
                       apply-analysis-filter
                       (crop-hhh dimensions)
                       dfn/abs
                       (dtt/clone {:datatype :float32}))
        local-sigma (estimate-local-sigma magnitudes ps)
        global-sigma (estimate-global-sigma magnitudes)]
    (upsample-sigma-map local-sigma global-sigma dimensions)))
