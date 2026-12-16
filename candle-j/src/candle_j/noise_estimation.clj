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
  (let [[_ x y] (dtype/shape magnitudes)]
    (dtt/select magnitudes
                :all
                (wrapped-indices x ps)
                (wrapped-indices y ps))))

(defn estimate-local-sigma [magnitudes ps]
  (let [[z x y] (dtype/shape magnitudes)
        z (long z)
        x (long x)
        y (long y)
        ps (long ps)
        side (inc (* 2 ps))
        area (* side side)
        mid (quot area 2)
        row-stride (+ y (* 2 ps))
        plane-stride (* (+ x (* 2 ps)) row-stride)
        ^floats src (dtype/->float-array
                     (circular-padding magnitudes ps))
        dst (float-array (* z x y))]

    (pfor/indexed-map-reduce
     (* z x)
     (fn [first-row nrows]
       (let [first-row (long first-row)
             window (float-array area)]
         (dotimes [r nrows]
           (let [row (+ first-row r)
                 k (quot row x)
                 i (rem row x)
                 input-start (+ (* k plane-stride) (* i row-stride))
                 output-start (* row y)]

             (dotimes [j y]
               (dotimes [u side]
                 (let [src-row (+ input-start (* u row-stride) j)
                       window-row (* u side)]
                   (System/arraycopy src src-row window window-row side)))
               (aset dst (+ output-start j) (float (/ (double (RankFilters/findNthLowestNumber
                                                               window (int area) (int mid))) 0.6745)))))))))

    (dtt/reshape dst [z x y])))

(defn upsample-sigma-map [local-sigma global-sigma [z x y :as dims]]
  (let [[_ h w] (dtype/shape local-sigma)
        h (long h)
        w (long w)
        x (long x)
        y (long y)
        sigma (float global-sigma)
        ^floats src (dtype/->float-array local-sigma)
        dst (float-array (* z x y))]
    (pfor/parallel-for row (* z x)
                       (let [k (quot row x)
                             i (rem row x)
                             src-row (* (+ (* (quot k 2) h) (quot i 2)) w)
                             dst-row (* row y)]
                         (dotimes [j y]
                           (let [val (aget src (+ src-row (quot j 2)))]
                             (aset dst (+ dst-row j) (Math/max sigma val))))))
    (dtt/reshape dst dims)))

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
